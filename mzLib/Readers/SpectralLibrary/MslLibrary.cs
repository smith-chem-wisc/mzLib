using Chromatography.RetentionTimePrediction;
using Easy.Common.Extensions;
using Omics.SpectralMatch.MslSpectralLibrary;
using Omics.SpectrumMatch;

namespace Readers.SpectralLibrary;

/// <summary>
/// Top-level user-facing façade for the .msl binary spectral library format.
///
/// <para>
/// <b>Two load modes are supported:</b>
/// <list type="bullet">
///   <item>
///     <term>Full load (<see cref="Load"/>)</term>
///     <description>
///       All precursor entries and fragment ions are read into memory. No file handle is held
///       open after loading. Best for libraries that fit comfortably in RAM. <see cref="Dispose"/>
///       is a no-op but safe to call.
///     </description>
///   </item>
///   <item>
///     <term>Index-only load (<see cref="LoadIndexOnly"/>)</term>
///     <description>
///       Only precursor metadata is loaded into memory; fragment blocks remain on disk and are
///       fetched on demand through an open <see cref="System.IO.FileStream"/>. Best for
///       multi-gigabyte libraries where loading all fragments would exhaust available RAM.
///       <b>Callers must call <see cref="Dispose"/> when finished</b> to release the file handle
///       (mandatory on Windows due to OS-level file locking).
///     </description>
///   </item>
/// </list>
/// </para>
///
/// <para>
/// All query operations produce identical results in both modes. The only observable difference
/// is that <see cref="IsIndexOnly"/> returns <see langword="true"/> in index-only mode and that
/// fragment ions for a given entry may be populated lazily rather than eagerly.
/// </para>
///
/// <para>
/// <b>Thread safety:</b> all read-only query methods (<see cref="QueryMzWindow"/>,
/// <see cref="TryGetEntry"/>, <see cref="GetAllEntries"/>, etc.) are safe to call from multiple
/// threads simultaneously. <see cref="Dispose"/> must not be called concurrently with any query
/// operation.
/// </para>
/// </summary>
public sealed class MslLibrary : IDisposable
{
	// ── Private state ─────────────────────────────────────────────────────────

	/// <summary>
	/// The in-memory query engine. Holds the m/z-sorted <see cref="MslPrecursorIndexEntry"/>
	/// array, the sequence/charge dictionary, the elution-group map, and the LRU entry cache.
	/// Non-null for the lifetime of this instance; nulled on <see cref="Dispose"/>.
	/// </summary>
	private MslIndex? _index;

	/// <summary>
	/// Neutral-mass index for top-down proteoform search. Non-null when the library contains
	/// at least one entry with <see cref="MslFormat.MoleculeType.Proteoform"/>; null otherwise.
	/// This is an <b>additional</b> index — proteoform entries are also present in
	/// <see cref="_index"/> for m/z-based DDA workflows.
	/// </summary>
	private readonly MslProteoformIndex? _proteoformIndex;

	/// <summary>
	/// The data container that owns the open <see cref="System.IO.FileStream"/> and
	/// the <see cref="MslLibraryData.LoadFragmentsOnDemand"/> implementation in index-only mode.
	/// Null in full-load mode and after <see cref="Dispose"/> has been called.
	/// </summary>
	private readonly MslLibraryData? _rawLibrary;

	/// <summary>
	/// Pre-computed statistics snapshot from the index. Cached once at construction so that
	/// property getters (<see cref="PrecursorCount"/>, <see cref="MinPrecursorMz"/>, etc.)
	/// execute in O(1) without re-querying the index.
	/// </summary>
	private readonly MslIndexStatistics _stats;

	/// <summary>
	/// Guards the disposed state so that concurrent callers see a consistent value and do not
	/// race with <see cref="Dispose"/>.
	/// </summary>
	private volatile bool _disposed;

	// ── Private constructor ───────────────────────────────────────────────────

	/// <summary>
	/// Internal constructor used by <see cref="Load"/>, <see cref="LoadIndexOnly"/>, and
	/// <see cref="WithCalibratedRetentionTimes"/>. All public entry points go through one of
	/// the static factory methods; direct construction is not exposed.
	/// </summary>
	/// <param name="index">
	///   Fully constructed <see cref="MslIndex"/> for this library. Ownership is transferred;
	///   will be disposed by <see cref="Dispose"/>.
	/// </param>
	/// <param name="header">
	///   Deserialized file header containing format version, flags, and section offsets.
	/// </param>
	/// <param name="isIndexOnly">
	///   <see langword="true"/> when the library was opened in index-only mode;
	///   <see langword="false"/> for full-load mode.
	/// </param>
	/// <param name="rawLibrary">
	///   The <see cref="MslLibraryData"/> data container holding the
	///   <see cref="System.IO.FileStream"/> and on-demand fragment loader in index-only mode.
	///   <see langword="null"/> in full-load mode.
	/// </param>
	/// <param name="proteoformIndex">
	///   Pre-built <see cref="MslProteoformIndex"/>, or <see langword="null"/> when the library
	///   contains no proteoform entries.
	/// </param>
	private MslLibrary(
		MslIndex index,
		MslFileHeader header,
		bool isIndexOnly,
		MslLibraryData? rawLibrary,
		MslProteoformIndex? proteoformIndex)
	{
		_index = index;
		Header = header;
		IsIndexOnly = isIndexOnly;
		_rawLibrary = rawLibrary;
		_proteoformIndex = proteoformIndex;
		_stats = index.GetStatistics();
	}

	// ── Static factory methods ────────────────────────────────────────────────

	/// <summary>
	/// Opens a .msl file and reads all precursor entries and fragment ions into memory.
	///
	/// <para>
	/// No file handle is retained after this method returns. The returned library is safe to use
	/// without calling <see cref="Dispose"/>, though disposing is always harmless.
	/// </para>
	///
	/// <para>
	/// Best for libraries that fit comfortably in RAM (typically &lt;~2 GB). For larger
	/// libraries use <see cref="LoadIndexOnly"/> instead.
	/// </para>
	/// </summary>
	/// <param name="filePath">
	///   Absolute or relative path to the .msl file. Must not be null or empty. The file must
	///   pass all five validation checks (magic, version, footer magic, precursor count, CRC-32).
	/// </param>
	/// <returns>
	///   A fully populated <see cref="MslLibrary"/> in full-load mode where
	///   <see cref="IsIndexOnly"/> is <see langword="false"/> and every entry's
	///   <c>MatchedFragmentIons</c> list is populated.
	/// </returns>
	/// <exception cref="ArgumentNullException"><paramref name="filePath"/> is null.</exception>
	/// <exception cref="FileNotFoundException">No file exists at <paramref name="filePath"/>.</exception>
	/// <exception cref="FormatException">Magic, version, or structural validation failed.</exception>
	/// <exception cref="InvalidDataException">CRC-32 checksum mismatch (data corruption).</exception>
	public static MslLibrary Load(string filePath)
	{
		ArgumentNullException.ThrowIfNull(filePath);

		// Delegate full deserialization to MslReader; receives an MslLibraryData container
		MslLibraryData rawLib = MslReader.Load(filePath);

		// Build the query index from the fully-loaded entries; the loader delegate is a direct
		// array index lookup because all fragments are already in memory.
		MslIndex index = MslIndex.Build(
			rawLib.Entries,
			i => i >= 0 && i < rawLib.Count ? rawLib.Entries[i] : null,
			maxBufferSize: 0);

		// Build the proteoform index when the library contains proteoform entries.
		MslProteoformIndex? proteoformIndex = BuildProteoformIndexIfNeeded(
			rawLib.Entries,
			i => i >= 0 && i < rawLib.Count ? rawLib.Entries[i] : null);

		return new MslLibrary(index, rawLib.Header, isIndexOnly: false,
			rawLibrary: null, proteoformIndex: proteoformIndex);
	}

	/// <summary>
	/// Reports, from the 64-byte file header alone, whether <see cref="LoadIndexOnly(string)"/>
	/// would open the file in index-only mode.
	///
	/// <para>
	/// A compressed file cannot be opened index-only: its fragment offsets point into the
	/// decompressed fragment section, not into the file. <see cref="LoadIndexOnly(string)"/> then
	/// loads the whole library instead, which takes the time and memory of a full load (for a
	/// 5.24 M-precursor library, 14 s and 13.9 GB instead of 4 s and 1.9 GB). Call this method
	/// first to choose a mode, warn the user, or refuse the file before paying for that load.
	/// </para>
	///
	/// <para>
	/// Only the header is read. The checksum and the rest of the file are not validated, so a
	/// damaged file can still fail when it is loaded.
	/// </para>
	/// </summary>
	/// <param name="filePath">Absolute or relative path to the .msl file. Must not be null.</param>
	/// <returns>
	///   <see langword="true"/> when the file is uncompressed and <see cref="LoadIndexOnly(string)"/>
	///   will open it index-only; <see langword="false"/> when it is compressed and will be loaded
	///   in full.
	/// </returns>
	/// <exception cref="ArgumentNullException"><paramref name="filePath"/> is null.</exception>
	/// <exception cref="FileNotFoundException">No file exists at <paramref name="filePath"/>.</exception>
	/// <exception cref="FormatException">
	///   The file is not an .msl file, is too short to hold a header, or has a format version this
	///   reader does not support.
	/// </exception>
	public static bool CanLoadIndexOnly(string filePath)
	{
		ArgumentNullException.ThrowIfNull(filePath);
		MslFileHeader header = MslReader.ReadHeaderOnly(filePath);
		return (header.FileFlags & MslFormat.FileFlagIsCompressed) == 0;
	}

	/// <summary>
	/// Opens a .msl file in index-only mode: precursor metadata is loaded into memory but
	/// fragment blocks remain on disk and are read lazily on demand.
	///
	/// <para>
	/// The returned library holds an open <see cref="System.IO.FileStream"/>.
	/// <b>Callers must call <see cref="Dispose"/> when finished</b> to release the file handle.
	/// On Windows, failing to dispose prevents the file from being moved or deleted while the
	/// library is in scope.
	/// </para>
	///
	/// <para>
	/// All query APIs produce identical results to those returned by <see cref="Load"/>. The
	/// difference is that <see cref="GetEntry(int)"/> and <see cref="GetAllEntries"/> trigger disk
	/// reads for fragment data rather than returning pre-populated objects.
	/// </para>
	///
	/// <para>
	/// <b>Compressed files:</b> when <see cref="MslFormat.FileFlagIsCompressed"/> is set in the
	/// file header, index-only mode is not available because fragment block offsets are relative
	/// to the decompressed buffer rather than absolute file positions. This method transparently
	/// falls back to full decompression in that case and returns a library with
	/// <see cref="IsIndexOnly"/> == <see langword="false"/> and
	/// <see cref="IsCompressed"/> == <see langword="true"/>. No exception is thrown. To find out
	/// before loading, call <see cref="CanLoadIndexOnly"/>.
	/// </para>
	/// </summary>
	/// <param name="filePath">
	///   Absolute or relative path to the .msl file. Must not be null or empty.
	/// </param>
	/// <returns>
	///   An <see cref="MslLibrary"/> in index-only mode for uncompressed files, or in full-load
	///   mode for compressed files (see compressed-file note above).
	/// </returns>
	/// <exception cref="ArgumentNullException"><paramref name="filePath"/> is null.</exception>
	/// <exception cref="FileNotFoundException">No file exists at <paramref name="filePath"/>.</exception>
	/// <exception cref="FormatException">Magic, version, or structural validation failed.</exception>
	/// <exception cref="InvalidDataException">CRC-32 checksum mismatch (data corruption).</exception>
	public static MslLibrary LoadIndexOnly(string filePath) =>
		LoadIndexOnly(filePath, DefaultIndexOnlyCacheSize);

	/// <summary>
	/// Number of full entries that <see cref="LoadIndexOnly(string)"/> keeps in its entry cache.
	/// </summary>
	public const int DefaultIndexOnlyCacheSize = 10_000;

	/// <summary>
	/// Opens a .msl file in index-only mode, as <see cref="LoadIndexOnly(string)"/>, with an entry
	/// cache of the given size.
	///
	/// <para>
	/// In index-only mode <see cref="GetEntry(int)"/> reads an entry's fragments from disk and keeps
	/// the entry in a cache, so that a second request for the same entry does not read the file
	/// again. The cache holds at most <paramref name="maxCachedEntries"/> entries and, when full,
	/// discards the entry that was added first. Whether it helps depends on the access pattern: a
	/// caller that reads each entry about once, or that re-reads an entry only after many other
	/// reads (a DIA search over overlapping isolation windows, for example), gets no hits and pays
	/// for the cache in memory and synchronization. Pass 0 to turn the cache off.
	/// </para>
	///
	/// <para>
	/// The cache size has no effect on a compressed file, which is always loaded in full (see
	/// <see cref="LoadIndexOnly(string)"/>); a fully loaded library needs no cache.
	/// </para>
	/// </summary>
	/// <param name="filePath">
	///   Absolute or relative path to the .msl file. Must not be null or empty.
	/// </param>
	/// <param name="maxCachedEntries">
	///   Maximum number of full entries kept in the cache; 0 turns the cache off.
	///   <see cref="DefaultIndexOnlyCacheSize"/> is the size used by <see cref="LoadIndexOnly(string)"/>.
	/// </param>
	/// <returns>
	///   An <see cref="MslLibrary"/> in index-only mode for uncompressed files, or in full-load
	///   mode for compressed files.
	/// </returns>
	/// <exception cref="ArgumentNullException"><paramref name="filePath"/> is null.</exception>
	/// <exception cref="ArgumentOutOfRangeException"><paramref name="maxCachedEntries"/> is negative.</exception>
	/// <exception cref="FileNotFoundException">No file exists at <paramref name="filePath"/>.</exception>
	/// <exception cref="FormatException">Magic, version, or structural validation failed.</exception>
	/// <exception cref="InvalidDataException">CRC-32 checksum mismatch (data corruption).</exception>
	public static MslLibrary LoadIndexOnly(string filePath, int maxCachedEntries)
	{
		ArgumentNullException.ThrowIfNull(filePath);
		ArgumentOutOfRangeException.ThrowIfNegative(maxCachedEntries);

		// Delegate to MslReader. For uncompressed files this returns a true index-only
		// MslLibraryData (IsIndexOnly = true) with an open FileStream for on-demand reads.
		// For compressed files, MslReader.LoadIndexOnly falls back to full-load and returns
		// an MslLibraryData with IsIndexOnly = false and all fragments already in memory.
		MslLibraryData rawLib = MslReader.LoadIndexOnly(filePath);

		MslIndex index;
		MslProteoformIndex? proteoformIndex;

		if (!rawLib.IsIndexOnly)
		{
			// Compressed-file fallback: rawLib is fully loaded — use direct array access,
			// same as the MslLibrary.Load path. Do not call LoadFragmentsOnDemand.
			index = MslIndex.Build(
				rawLib.Entries,
				i => i >= 0 && i < rawLib.Count ? rawLib.Entries[i] : null,
				maxBufferSize: 0);

			proteoformIndex = BuildProteoformIndexIfNeeded(
				rawLib.Entries,
				i => i >= 0 && i < rawLib.Count ? rawLib.Entries[i] : null);

			// rawLib has no open stream for compressed files; no rawLibrary to retain.
			return new MslLibrary(index, rawLib.Header, isIndexOnly: false,
				rawLibrary: null, proteoformIndex: proteoformIndex);
		}

		// Uncompressed index-only path: capture rawLib in the loader closure.
		// On index cache miss the delegate reads the fragment block from the open file.
		Func<int, MslLibraryEntry?> loader = i =>
		{
			if (i < 0 || i >= rawLib.Count)
				return null;
			// The fragments go on a copy of the skeleton, never on the skeleton itself: rawLib.Entries
			// lives as long as the library, so fragments stored there would never be released and
			// the LRU bound would not limit memory.
			return rawLib.Entries[i].WithFragments(rawLib.LoadFragmentsOnDemand(i));
		};

		// Defer the sequence/charge dictionary: building it here would call the loader for EVERY entry,
		// which in index-only mode reads every fragment block from disk — defeating index-only. It is
		// built lazily if TryGetBySequenceCharge is ever called.
		index = MslIndex.Build(rawLib.Entries, loader, deferSeqChargeIndex: true,
			maxBufferSize: maxCachedEntries);
		proteoformIndex = BuildProteoformIndexIfNeeded(rawLib.Entries, loader);

		return new MslLibrary(index, rawLib.Header, isIndexOnly: true,
			rawLibrary: rawLib, proteoformIndex: proteoformIndex);
	}

	/// <summary>
	/// Serializes a list of <see cref="MslLibraryEntry"/> objects to a .msl binary file.
	///
	/// <para>
	/// The write is atomic: bytes are first written to a temporary file and then the temporary
	/// file is renamed to <paramref name="filePath"/>, so a failed write never leaves a
	/// partially-written file at the destination path.
	/// </para>
	///
	/// <para>
	/// Fragment intensities are normalized per precursor (max = 1.0) and fragment records within
	/// each precursor are sorted by m/z ascending before writing.
	/// </para>
	/// </summary>
	/// <param name="filePath">
	///   Destination file path. Created or overwritten. The parent directory must already exist.
	/// </param>
	/// <param name="entries">
	///   Ordered list of library entries to write. Must not be null. May be empty, which produces
	///   a valid zero-precursor .msl file.
	/// </param>
	/// <exception cref="ArgumentNullException">
	///   <paramref name="filePath"/> or <paramref name="entries"/> is null.
	/// </exception>
	/// <exception cref="IOException">An I/O error occurred while writing the file.</exception>
	public static void Save(string filePath, IReadOnlyList<MslLibraryEntry> entries)
	{
		ArgumentNullException.ThrowIfNull(filePath);
		ArgumentNullException.ThrowIfNull(entries);

		MslWriter.Write(filePath, entries);
	}

	/// <summary>
	/// Converts a list of <see cref="LibrarySpectrum"/> objects to <see cref="MslLibraryEntry"/>
	/// instances and serializes them to a .msl binary file.
	///
	/// <para>
	/// Extended metadata fields that have no representation in <see cref="LibrarySpectrum"/>
	/// (ion mobility, protein accession, q-value, etc.) are initialized to sensible defaults
	/// by <see cref="MslLibraryEntry.FromLibrarySpectrum"/>.
	/// </para>
	///
	/// <para>The write is atomic; see <see cref="Save"/> for details.</para>
	/// </summary>
	/// <param name="filePath">
	///   Destination file path. Created or overwritten. The parent directory must already exist.
	/// </param>
	/// <param name="spectra">
	///   Library spectra to convert and write. Must not be null. May be empty.
	/// </param>
	/// <exception cref="ArgumentNullException">
	///   <paramref name="filePath"/> or <paramref name="spectra"/> is null.
	/// </exception>
	/// <exception cref="IOException">An I/O error occurred while writing the file.</exception>
	public static void SaveFromLibrarySpectra(string filePath, IReadOnlyList<LibrarySpectrum> spectra)
	{
		ArgumentNullException.ThrowIfNull(filePath);
		ArgumentNullException.ThrowIfNull(spectra);

		// Convert each LibrarySpectrum to an MslLibraryEntry, then delegate to the primary Save path
		var entries = new List<MslLibraryEntry>(spectra.Count);
		for (int i = 0; i < spectra.Count; i++)
			entries.Add(MslWriter.ConvertForWrite(spectra[i], i, nameof(spectra)));

		MslWriter.Write(filePath, entries);
	}

	// ── Private helpers ───────────────────────────────────────────────────────

	/// <summary>
	/// Scans <paramref name="entries"/> for any entry with
	/// <see cref="MslFormat.MoleculeType.Proteoform"/>. When at least one is found,
	/// delegates to <see cref="MslProteoformIndex.Build"/> and returns the result;
	/// otherwise returns <see langword="null"/>.
	/// </summary>
	private static MslProteoformIndex? BuildProteoformIndexIfNeeded(
		IReadOnlyList<MslLibraryEntry> entries,
		Func<int, MslLibraryEntry?> loader)
	{
		for (int i = 0; i < entries.Count; i++)
		{
			if (entries[i].MoleculeType == MslFormat.MoleculeType.Proteoform)
				return MslProteoformIndex.Build(entries, loader);
		}

		return null;
	}

	// ── Public properties ─────────────────────────────────────────────────────

	/// <summary>
	/// Total number of precursor entries in the library, including both targets and decoys.
	/// Equivalent to <c>TargetCount + DecoyCount</c>. Available in O(1) in both load modes
	/// because it is derived from the pre-computed statistics snapshot.
	/// </summary>
	public int PrecursorCount => _stats.TotalPrecursors;

	/// <summary>
	/// Number of non-decoy (target) precursor entries in the library.
	/// Satisfies the invariant <c>TargetCount + DecoyCount == PrecursorCount</c>.
	/// </summary>
	public int TargetCount => _stats.TargetPrecursors;

	/// <summary>
	/// Number of decoy precursor entries in the library.
	/// Satisfies the invariant <c>TargetCount + DecoyCount == PrecursorCount</c>.
	/// </summary>
	public int DecoyCount => _stats.DecoyPrecursors;

	/// <summary>
	/// Smallest precursor m/z value among all entries, in Thomson (m/z) units.
	/// Returns <see cref="float.PositiveInfinity"/> when the library contains no entries.
	/// </summary>
	public float MinPrecursorMz => _stats.MinPrecursorMz;

	/// <summary>
	/// Largest precursor m/z value among all entries, in Thomson (m/z) units.
	/// Returns <see cref="float.NegativeInfinity"/> when the library contains no entries.
	/// </summary>
	public float MaxPrecursorMz => _stats.MaxPrecursorMz;

	/// <summary>
	/// Deserialized file header providing format version, file-level flags, and byte offsets
	/// of each binary section within the .msl file. Immutable after construction.
	/// </summary>
	public MslFileHeader Header { get; }

	/// <summary>
	/// <see langword="true"/> when this instance was opened via <see cref="LoadIndexOnly"/>;
	/// <see langword="false"/> when opened via <see cref="Load"/>.
	///
	/// In index-only mode, fragment ions for each precursor are loaded from disk on demand
	/// rather than pre-populated in memory. Callers must <see cref="Dispose"/> index-only
	/// libraries to release the underlying file handle.
	/// </summary>
	public bool IsIndexOnly { get; }

	/// <summary>
	/// True when the library file was written with zstd block compression
	/// (<see cref="MslFormat.FileFlagIsCompressed"/> is set in <see cref="Header"/>).
	/// Compressed libraries always load in full-load mode regardless of which
	/// Load method was called; <see cref="IsIndexOnly"/> is always <see langword="false"/>
	/// for compressed files.
	/// </summary>
	public bool IsCompressed => (Header.FileFlags & MslFormat.FileFlagIsCompressed) != 0;

	/// <summary>
	/// Proteoform-specific neutral-mass index, populated when the library contains entries
	/// with <see cref="MslFormat.MoleculeType.Proteoform"/>.
	/// <see langword="null"/> when no proteoform entries are present.
	///
	/// <para>
	/// Use <see cref="QueryProteoformMassWindow"/> for the common window-query pattern, or
	/// access this property directly for more advanced operations on the index.
	/// </para>
	/// </summary>
	public MslProteoformIndex? ProteoformIndex => _proteoformIndex;

	/// <summary>
	/// Number of entries with <see cref="MslFormat.MoleculeType.Proteoform"/> in the library.
	/// Equivalent to <see cref="MslProteoformIndex.Count"/> when <see cref="ProteoformIndex"/>
	/// is non-null; otherwise 0.
	/// </summary>
	public int ProteoformCount => _proteoformIndex?.Count ?? 0;

	/// <summary>
	/// Number of entries with <see cref="MslFormat.MoleculeType.Peptide"/> in the library.
	/// Computed as <c>PrecursorCount − ProteoformCount</c>; this is correct because peptide
	/// and proteoform are the two primary molecule types and all other types (oligonucleotide,
	/// glycopeptide) are not currently tracked by a separate count.
	/// </summary>
	public int PeptideCount => PrecursorCount - ProteoformCount;

	// ── Disposal guard ────────────────────────────────────────────────────────

	/// <summary>
	/// Throws <see cref="ObjectDisposedException"/> when called after <see cref="Dispose"/>.
	/// Every public method that touches <see cref="_index"/> must call this first.
	/// </summary>
	/// <exception cref="ObjectDisposedException">This instance has already been disposed.</exception>
	private void ThrowIfDisposed()
	{
		if (_disposed)
			throw new ObjectDisposedException(nameof(MslLibrary),
				"This MslLibrary instance has been disposed and can no longer be used.");
	}

	// ── DDA-style lookup ──────────────────────────────────────────────────────

	/// <summary>
	/// Attempts to find the precursor whose modified sequence and charge state match the
	/// given arguments and returns the corresponding <see cref="MslLibraryEntry"/>.
	///
	/// <para>
	/// In full-load mode the returned entry already contains fully populated fragment ions.
	/// In index-only mode fragment ions are loaded from disk on demand via the LRU cache inside
	/// <see cref="MslIndex"/>; the returned entry is therefore fully populated in both modes.
	/// </para>
	///
	/// <para>
	/// The lookup is O(1): a pre-built dictionary keyed on
	/// <c>"{modifiedSequence}/{charge}"</c> is consulted inside <see cref="MslIndex"/>.
	/// Key comparison is case-sensitive ordinal.
	/// </para>
	/// </summary>
	/// <param name="modifiedSequence">
	///   The modified sequence in mzLib bracket notation, e.g.
	///   <c>"PEPTM[Common Variable:Oxidation on M]IDE"</c>. Must not be null.
	/// </param>
	/// <param name="charge">Precursor charge state (typically 1–6).</param>
	/// <param name="entry">
	///   When this method returns <see langword="true"/>, contains the matching
	///   <see cref="MslLibraryEntry"/> with fragment ions populated; otherwise
	///   <see langword="null"/>.
	/// </param>
	/// <returns>
	///   <see langword="true"/> if a matching precursor was found; <see langword="false"/>
	///   otherwise.
	/// </returns>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public bool TryGetEntry(string modifiedSequence, int charge, out MslLibraryEntry? entry)
	{
		ThrowIfDisposed();

		if (!_index!.TryGetBySequenceCharge(modifiedSequence, charge, out MslPrecursorIndexEntry indexEntry))
		{
			entry = null;
			return false;
		}

		// Delegate to the index's LRU-buffered loader, which handles both full-load
		// (direct array access) and index-only (on-demand disk read) transparently.
		entry = _index.GetEntry(indexEntry.PrecursorIdx);
		return entry is not null;
	}

	/// <summary>
	/// Attempts to find a precursor by modified sequence and charge state and returns it as a
	/// <see cref="LibrarySpectrum"/> compatible with the MetaMorpheus spectral-angle scoring
	/// pipeline.
	///
	/// <para>
	/// This method has the same signature as
	/// <see cref="SpectralLibrary.TryGetSpectrum(string, int, out LibrarySpectrum)"/> and is
	/// the primary interop point between <see cref="MslLibrary"/> and MetaMorpheus. Callers
	/// that currently accept a <see cref="SpectralLibrary"/> can be adapted to accept an
	/// <see cref="MslLibrary"/> by replacing the <c>TryGetSpectrum</c> call with this method.
	/// </para>
	///
	/// <para>
	/// The conversion from <see cref="MslLibraryEntry"/> to <see cref="LibrarySpectrum"/> is
	/// performed by <see cref="MslLibraryEntry.ToLibrarySpectrum"/>. Internal-fragment metadata
	/// (<c>SecondaryProductType</c>, <c>SecondaryFragmentNumber</c>) is not round-trippable
	/// through <see cref="LibrarySpectrum"/> and is therefore dropped during conversion.
	/// </para>
	/// </summary>
	/// <param name="sequence">
	///   Modified sequence in mzLib bracket notation. Must not be null. Case-sensitive.
	/// </param>
	/// <param name="charge">Precursor charge state.</param>
	/// <param name="librarySpectrum">
	///   When this method returns <see langword="true"/>, contains the matching spectrum;
	///   otherwise <see langword="null"/>.
	/// </param>
	/// <returns>
	///   <see langword="true"/> if the precursor was found and successfully converted;
	///   <see langword="false"/> otherwise.
	/// </returns>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public bool TryGetLibrarySpectrum(string sequence, int charge, out LibrarySpectrum? librarySpectrum)
	{
		ThrowIfDisposed();

		if (!TryGetEntry(sequence, charge, out MslLibraryEntry? entry) || entry is null)
		{
			librarySpectrum = null;
			return false;
		}

		librarySpectrum = entry.ToLibrarySpectrum();
		return true;
	}

	// ── DIA window queries ────────────────────────────────────────────────────

	/// <summary>
	/// Returns a span of all <see cref="MslPrecursorIndexEntry"/> values whose
	/// <c>PrecursorMz</c> falls within the inclusive range [<paramref name="mzLow"/>,
	/// <paramref name="mzHigh"/>].
	///
	/// <para>
	/// <b>Zero-allocation.</b> The span is a slice of the internal sorted array inside
	/// <see cref="MslIndex"/>; no heap allocation occurs on any call path.
	/// The span is valid until this library instance is disposed.
	/// </para>
	///
	/// <para>
	/// This is the hot-path entry point for DIA isolation window queries. To load the
	/// full entry for a candidate, call <see cref="GetEntry(int)"/> with its
	/// <see cref="MslPrecursorIndexEntry.PrecursorIdx"/>.
	/// </para>
	/// </summary>
	/// <param name="mzLow">Inclusive lower bound of the m/z window (Thomson).</param>
	/// <param name="mzHigh">Inclusive upper bound of the m/z window (Thomson).</param>
	/// <returns>
	///   A <see cref="ReadOnlySpan{T}"/> of matching index entries in ascending
	///   <c>PrecursorMz</c> order. Empty span when no entries fall in the window.
	/// </returns>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public ReadOnlySpan<MslPrecursorIndexEntry> QueryMzWindow(float mzLow, float mzHigh)
	{
		ThrowIfDisposed();
		return _index!.QueryMzRange(mzLow, mzHigh);
	}

	/// <summary>
	/// Returns all precursor index entries that pass m/z, retention-time, and optionally
	/// ion-mobility window filters.
	///
	/// <para>
	/// The result buffer is rented from <see cref="System.Buffers.ArrayPool{T}"/>.
	/// <b>The caller must call <see cref="MslWindowResults.Dispose"/> on the returned value</b>
	/// (typically via a <c>using</c> statement) to return the buffer to the pool. Failure to
	/// dispose does not corrupt data but will defeat the purpose of pooling and generate GC
	/// pressure.
	/// </para>
	///
	/// <para>
	/// The ion-mobility filter is skipped entirely when both <paramref name="imLow"/> and
	/// <paramref name="imHigh"/> are 0.
	/// </para>
	/// </summary>
	/// <param name="mzLow">Inclusive lower bound of the precursor m/z window.</param>
	/// <param name="mzHigh">Inclusive upper bound of the precursor m/z window.</param>
	/// <param name="rtLow">
	///   Inclusive lower bound of the retention-time (iRT) window. An entry with no retention
	///   time (NaN) passes any window.
	/// </param>
	/// <param name="rtHigh">Inclusive upper bound of the retention-time (iRT) window.</param>
	/// <param name="imLow">
	///   Inclusive lower bound of the ion-mobility window. Pass 0 (along with
	///   <paramref name="imHigh"/> == 0) to skip the ion-mobility filter entirely.
	/// </param>
	/// <param name="imHigh">
	///   Inclusive upper bound of the ion-mobility window. Pass 0 (along with
	///   <paramref name="imLow"/> == 0) to skip the ion-mobility filter entirely.
	/// </param>
	/// <param name="includeDecoys">
	///   When <see langword="true"/>, decoy precursors are included in the result.
	///   When <see langword="false"/> (default), only target precursors are returned.
	/// </param>
	/// <returns>
	///   An <see cref="MslWindowResults"/> containing all matching entries in ascending
	///   <c>PrecursorMz</c> order. The caller must dispose this value.
	/// </returns>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public MslWindowResults QueryWindow(
		float mzLow, float mzHigh,
		float rtLow, float rtHigh,
		float imLow = 0f, float imHigh = 0f,
		bool includeDecoys = false)
	{
		ThrowIfDisposed();
		return _index!.QueryWindow(mzLow, mzHigh, rtLow, rtHigh, imLow, imHigh, includeDecoys);
	}

	/// <summary>
	/// Returns the full <see cref="MslLibraryEntry"/> for the precursor at
	/// zero-based precursor index <paramref name="precursorIdx"/>: the precursor's position in
	/// the file (<see cref="MslPrecursorIndexEntry.PrecursorIdx"/>), not its rank in m/z order.
	///
	/// <para>
	/// In full-load mode the entry is retrieved from the in-memory array.
	/// In index-only mode fragment ions are loaded from disk on the first access to each
	/// entry; subsequent accesses for the same entry are served from the LRU cache inside
	/// <see cref="MslIndex"/> without additional disk I/O (until the entry is evicted).
	/// </para>
	///
	/// <para>
	/// In index-only mode, each load after an eviction returns a new object. Do not key
	/// dictionaries on the returned reference or compare entries with
	/// <see cref="object.ReferenceEquals"/>; use <see cref="MslPrecursorIndexEntry.PrecursorIdx"/>
	/// or <see cref="MslLibraryEntry.Name"/> as the key.
	/// </para>
	///
	/// <para>
	/// The <see cref="MslPrecursorIndexEntry.PrecursorIdx"/> field returned by
	/// <see cref="QueryMzWindow"/> and <see cref="QueryWindow"/> is the correct value
	/// to pass here.
	/// </para>
	/// </summary>
	/// <param name="precursorIdx">
	///   Zero-based precursor index as stored in
	///   <see cref="MslPrecursorIndexEntry.PrecursorIdx"/>. Out-of-range values return
	///   <see langword="null"/>.
	/// </param>
	/// <returns>
	///   The fully populated <see cref="MslLibraryEntry"/>, or <see langword="null"/> when
	///   the index is out of range or the entry cannot be loaded.
	/// </returns>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public MslLibraryEntry? GetEntry(int precursorIdx)
	{
		ThrowIfDisposed();
		return _index!.GetEntry(precursorIdx);
	}

	/// <summary>
	/// Returns the entry for <paramref name="precursorIdx"/>, optionally without reading its
	/// fragment ions.
	///
	/// <para>
	/// With <paramref name="includeFragments"/> = <see langword="true"/> this is
	/// <see cref="GetEntry(int)"/>.
	/// </para>
	///
	/// <para>
	/// With <see langword="false"/>, use it when only precursor metadata is needed: sequence,
	/// charge, m/z, retention time, decoy flag, protein accession, name and gene.
	/// <list type="bullet">
	///   <item>In index-only mode it reads nothing from disk and does not touch the LRU cache.
	///   <c>MatchedFragmentIons</c> is empty.</item>
	///   <item>In full-load mode the fragments are already in memory, so it returns the same
	///   entry as <see cref="GetEntry(int)"/>, fragments included.</item>
	/// </list>
	/// Do not rely on <c>MatchedFragmentIons</c> being empty or full when passing
	/// <see langword="false"/>.
	/// </para>
	///
	/// <para>
	/// The returned entry is shared. Do not modify it.
	/// </para>
	/// </summary>
	/// <param name="precursorIdx">
	///   Zero-based precursor index as stored in
	///   <see cref="MslPrecursorIndexEntry.PrecursorIdx"/>. Out-of-range values return
	///   <see langword="null"/>.
	/// </param>
	/// <param name="includeFragments">
	///   <see langword="false"/> to skip reading fragment ions in index-only mode.
	/// </param>
	/// <returns>
	///   The entry, or <see langword="null"/> when the index is out of range or the entry
	///   cannot be loaded.
	/// </returns>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public MslLibraryEntry? GetEntry(int precursorIdx, bool includeFragments)
	{
		ThrowIfDisposed();

		if (includeFragments || _rawLibrary is null || !_rawLibrary.IsIndexOnly)
			return _index!.GetEntry(precursorIdx);

		// Index-only: the skeleton holds every metadata field and is never given fragments
		// (the loader copies it), so it can be returned as is.
		IReadOnlyList<MslLibraryEntry> skeletons = _rawLibrary.Entries;
		return precursorIdx >= 0 && precursorIdx < skeletons.Count ? skeletons[precursorIdx] : null;
	}

	/// <summary>
	/// Returns the number of fragment ions stored for <paramref name="precursorIdx"/>, so a caller
	/// can size the buffer for <see cref="ReadFragments"/>.
	///
	/// <para>
	/// It reads nothing from disk. In index-only mode the count comes from the precursor record and
	/// the LRU cache is not touched; in full-load mode it comes from the entry in memory.
	/// </para>
	/// </summary>
	/// <param name="precursorIdx">
	///   Zero-based precursor index, as for <see cref="GetEntry(int)"/>.
	/// </param>
	/// <returns>The entry's fragment count (at most 32,767).</returns>
	/// <exception cref="ArgumentOutOfRangeException">
	///   <paramref name="precursorIdx"/> is outside [0, <see cref="PrecursorCount"/>).
	/// </exception>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public int GetFragmentCount(int precursorIdx)
	{
		ThrowIfDisposed();

		MslLibraryData? raw = _rawLibrary;
		if (raw is not null && raw.IsIndexOnly)
		{
			ThrowIfPrecursorOutOfRange(precursorIdx, raw.Count);
			return raw.GetFragmentCount(precursorIdx);
		}

		return InMemoryFragments(precursorIdx)?.Count ?? 0;
	}

	/// <summary>
	/// Copies the fragment ions of <paramref name="precursorIdx"/> into
	/// <paramref name="destination"/> and returns how many it wrote. It allocates nothing, so a
	/// search that reads millions of entries does not create millions of objects.
	///
	/// <para>
	/// The values are those of <see cref="GetEntry(int)"/>'s <c>MatchedFragmentIons</c>, in the same
	/// order (the order in the file), as <see cref="MslFragmentValue"/> structs.
	/// <list type="bullet">
	///   <item>In index-only mode the fragments are read from the file (memory-mapped on local
	///   drives, positional reads elsewhere) into a small stack buffer and decoded into
	///   <paramref name="destination"/>. The LRU cache is neither read nor filled.</item>
	///   <item>In full-load mode, and for a compressed file opened with
	///   <see cref="LoadIndexOnly(string)"/> (which loads it in full), they are copied from the
	///   entry in memory.</item>
	/// </list>
	/// </para>
	///
	/// <para>
	/// Size <paramref name="destination"/> with <see cref="GetFragmentCount"/>, or use one buffer of
	/// 32,767 (the most fragments an entry can hold). Safe to call from several threads at once.
	/// </para>
	/// </summary>
	/// <param name="precursorIdx">
	///   Zero-based precursor index, as for <see cref="GetEntry(int)"/>.
	/// </param>
	/// <param name="destination">Receives the fragments, starting at index 0.</param>
	/// <returns>The number of fragments written, which is the entry's fragment count.</returns>
	/// <exception cref="ArgumentOutOfRangeException">
	///   <paramref name="precursorIdx"/> is outside [0, <see cref="PrecursorCount"/>).
	/// </exception>
	/// <exception cref="ArgumentException">
	///   <paramref name="destination"/> is shorter than the entry's fragment count. Nothing is written.
	/// </exception>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public int ReadFragments(int precursorIdx, Span<MslFragmentValue> destination)
	{
		ThrowIfDisposed();

		MslLibraryData? raw = _rawLibrary;
		if (raw is not null && raw.IsIndexOnly)
		{
			ThrowIfPrecursorOutOfRange(precursorIdx, raw.Count);
			return raw.ReadFragments(precursorIdx, destination);
		}

		List<MslFragmentIon>? ions = InMemoryFragments(precursorIdx);
		int count = ions?.Count ?? 0;
		if (destination.Length < count)
			throw new ArgumentException(
				$"The destination holds {destination.Length} fragments; precursor {precursorIdx} has {count}.",
				nameof(destination));

		for (int k = 0; k < count; k++)
			destination[k] = new MslFragmentValue(ions![k]);
		return count;
	}

	/// <summary>
	/// Fragments of an entry held in memory (full load, the compressed-file fallback, or a library
	/// built in memory). The index returns the stored entry itself, not a copy.
	/// </summary>
	/// <exception cref="ArgumentOutOfRangeException"><paramref name="precursorIdx"/> is out of range.</exception>
	private List<MslFragmentIon>? InMemoryFragments(int precursorIdx)
	{
		MslLibraryEntry entry = _index!.GetEntry(precursorIdx)
			?? throw new ArgumentOutOfRangeException(nameof(precursorIdx),
				$"Index {precursorIdx} is out of range [0, {PrecursorCount}).");
		return entry.MatchedFragmentIons;
	}

	private static void ThrowIfPrecursorOutOfRange(int precursorIdx, int count)
	{
		if ((uint)precursorIdx >= (uint)count)
			throw new ArgumentOutOfRangeException(nameof(precursorIdx),
				$"Index {precursorIdx} is out of range [0, {count}).");
	}

	/// <summary>Live index statistics, including the <see cref="GetEntry(int)"/> cache counters (tests only).</summary>
	internal MslIndexStatistics IndexStatisticsForTesting => _index!.GetStatistics();

	// ── Proteoform window query ───────────────────────────────────────────────

	/// <summary>
	/// Queries the proteoform index by neutral monoisotopic mass window.
	///
	/// <para>
	/// This is the primary entry point for top-down DDA search. The caller supplies a
	/// deconvoluted neutral mass with an appropriate tolerance window (e.g. ±5 Da or ±10 ppm
	/// converted to absolute Da at the target mass) and receives all library proteoform
	/// candidates whose neutral mass falls within that window.
	/// </para>
	///
	/// <para>
	/// Equivalent to calling <see cref="ProteoformIndex"/>?.QueryMassWindow(...).
	/// Returns an empty span when no proteoform index is present (peptide-only libraries).
	/// </para>
	///
	/// <para>
	/// <b>Zero-allocation</b> when <paramref name="includeDecoys"/> is
	/// <see langword="true"/>; returns a span slice of the internal sorted array.
	/// </para>
	/// </summary>
	/// <param name="minMass">Lower neutral mass bound in daltons (inclusive).</param>
	/// <param name="maxMass">Upper neutral mass bound in daltons (inclusive).</param>
	/// <param name="includeDecoys">
	///   When <see langword="true"/> (default), decoy entries are included.
	///   When <see langword="false"/>, decoy entries are filtered out (allocates a copy).
	/// </param>
	/// <returns>
	///   A <see cref="ReadOnlySpan{T}"/> of matching <see cref="MslProteoformIndexEntry"/>
	///   values in ascending neutral mass order. Empty span when no entries match or when
	///   the library contains no proteoform entries.
	/// </returns>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public ReadOnlySpan<MslProteoformIndexEntry> QueryProteoformMassWindow(
		double minMass,
		double maxMass,
		bool includeDecoys = true)
	{
		ThrowIfDisposed();

		if (_proteoformIndex is null)
			return ReadOnlySpan<MslProteoformIndexEntry>.Empty;

		return _proteoformIndex.QueryMassWindow(minMass, maxMass, includeDecoys);
	}

	/// <summary>
	/// Queries the proteoform index for candidates within a neutral mass window and scores
	/// them against the supplied deconvoluted peaks in one call.
	///
	/// <para>
	/// Equivalent to calling <see cref="QueryProteoformMassWindow"/> followed by
	/// <see cref="MslProteoformScorer.Score(ReadOnlySpan{MslProteoformIndexEntry}, MslLibrary, IReadOnlyList{DeconvolutedPeak}, double, int)"/>.
	/// </para>
	///
	/// <para>
	/// Returns an empty list (not an exception) when this library contains no proteoform
	/// entries — i.e. when <see cref="ProteoformIndex"/> is null. Peptide-only libraries
	/// are therefore safe to pass to this method without a prior null check.
	/// </para>
	/// </summary>
	/// <param name="precursorNeutralMass">
	///   Deconvoluted precursor neutral mass in daltons.
	/// </param>
	/// <param name="massTolerance">
	///   Half-width of the neutral mass search window in daltons.
	///   Candidates within [<paramref name="precursorNeutralMass"/> − <paramref name="massTolerance"/>,
	///   <paramref name="precursorNeutralMass"/> + <paramref name="massTolerance"/>] are scored.
	///   Recommended value for top-down deconvolution: 10 Da.
	/// </param>
	/// <param name="deconvolutedPeaks">
	///   Deconvoluted fragment peaks from the experimental MS2 spectrum. Must not be null.
	/// </param>
	/// <param name="fragmentMassTolerance">
	///   Fragment matching mass tolerance as a fraction (ppm × 1e-6). Default: 20e-6 (20 ppm).
	/// </param>
	/// <param name="minMatchedFragments">
	///   Minimum matched fragments required to include a candidate. Default: 3.
	/// </param>
	/// <returns>
	///   <see cref="MslProteoformScoringResult"/> list sorted by composite score descending.
	///   Empty when no proteoform index is present or no candidates pass the fragment filter.
	/// </returns>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	/// <exception cref="ArgumentNullException"><paramref name="deconvolutedPeaks"/> is null.</exception>
	public List<MslProteoformScoringResult> ScoreProteoformCandidates(
		double precursorNeutralMass,
		double massTolerance,
		IReadOnlyList<DeconvolutedPeak> deconvolutedPeaks,
		double fragmentMassTolerance = 20e-6,
		int minMatchedFragments = 3)
	{
		ThrowIfDisposed();
		ArgumentNullException.ThrowIfNull(deconvolutedPeaks);

		// Return empty list (not exception) for peptide-only libraries.
		if (_proteoformIndex is null)
			return new List<MslProteoformScoringResult>();

		ReadOnlySpan<MslProteoformIndexEntry> candidates =
			_proteoformIndex.QueryMassWindow(
				precursorNeutralMass - massTolerance,
				precursorNeutralMass + massTolerance);

		return MslProteoformScorer.Score(
			candidates,
			this,
			deconvolutedPeaks,
			fragmentMassTolerance,
			minMatchedFragments);
	}

	// ── Bulk enumeration ──────────────────────────────────────────────────────

	/// <summary>
	/// Lazily enumerates all library entries in ascending precursor m/z order.
	///
	/// <para>
	/// In full-load mode each entry is already fully populated in memory.
	/// In index-only mode fragment ions are loaded from disk as each entry is yielded.
	/// Because the LRU cache has a finite capacity, do not retain references to previously
	/// yielded entries if memory is constrained — the fragments backing an evicted entry will
	/// not be reloaded automatically.
	/// </para>
	///
	/// <para>
	/// <b>Cost in index-only mode:</b> a full enumeration reads every fragment block in the
	/// file, one entry at a time. To read only precursor metadata (sequence, charge, protein
	/// accession), loop over the index and call <see cref="GetEntry(int, bool)"/> with
	/// <c>includeFragments: false</c>, which reads nothing from disk.
	/// </para>
	///
	/// <para>
	/// Iterating the sequence to completion while the library is disposed is safe — the
	/// enumerator checks for disposal before yielding each entry and stops cleanly.
	/// </para>
	/// </summary>
	/// <param name="includeDecoys">
	///   When <see langword="true"/> (default), decoy entries are included in the sequence.
	///   When <see langword="false"/>, only target entries are yielded.
	/// </param>
	/// <returns>
	///   An <see cref="IEnumerable{T}"/> of <see cref="MslLibraryEntry"/> in ascending m/z
	///   order. Each entry has its <c>MatchedFragmentIons</c> list populated before being yielded.
	/// </returns>
	/// <exception cref="ObjectDisposedException">
	///   Thrown when the first call to <c>IEnumerator{T}.MoveNext</c> is made after
	///   this instance has been disposed.
	/// </exception>
	public IEnumerable<MslLibraryEntry> GetAllEntries(bool includeDecoys = true)
	{
		ThrowIfDisposed();

		// Snapshot the m/z-sorted index entries into an array before entering the iterator.
		// ReadOnlySpan<T> cannot be stored as a local in an iterator method (yield return)
		// under C# 12 (CS9202); copying to an array is the idiomatic workaround.
		MslPrecursorIndexEntry[] all = _index!.QueryMzRange(float.MinValue, float.MaxValue).ToArray();

		foreach (MslPrecursorIndexEntry indexEntry in all)
		{
			// Disposed mid-enumeration: stop cleanly, as documented. Dispose clears _index, so
			// reading through it would throw NullReferenceException.
			MslIndex? index = _index;
			if (_disposed || index is null)
				yield break;

			// Apply the decoy filter before triggering a potentially expensive disk read
			if (!includeDecoys && indexEntry.IsDecoy == 1)
				continue;

			MslLibraryEntry? entry;
			try
			{
				entry = index.GetEntry(indexEntry.PrecursorIdx);
			}
			catch (ObjectDisposedException) when (_disposed)
			{
				// Disposed by another thread between the check above and the read.
				yield break;
			}
			if (entry is not null)
				yield return entry;
		}
	}

	// ── RT calibration ────────────────────────────────────────────────────────

	/// <summary>
	/// Returns a new <see cref="MslLibrary"/> that shares the same fragment data as this
	/// instance but uses a new <see cref="MslIndex"/> with calibrated retention times.
	///
	/// <para>
	/// The calibration formula applied to every precursor's stored iRT value is:
	/// <code>calibratedRT = (float)(slope × iRT + intercept)</code>
	/// </para>
	///
	/// <para>
	/// When the library contains proteoform entries, the <see cref="ProteoformIndex"/> is
	/// also calibrated using the same linear function. Both indexes are updated atomically
	/// in the sense that the new library returned by this method has consistent RT values
	/// across both indexes.
	/// </para>
	///
	/// <para>
	/// <b>This instance is not modified.</b> The new library holds its own index, but it reads
	/// fragments through the original's open file (in index-only mode) and shares its raw
	/// data. Dispose the new library before the original: once the original is disposed, the
	/// new library's reads fail with <see cref="ObjectDisposedException"/>.
	/// </para>
	///
	/// <para>
	/// Only the index moves. The entries themselves keep their <c>RetentionTime</c> and
	/// <c>RtIsCalibrated</c>, so <see cref="GetEntry(int, bool)"/> still returns the stored
	/// value, and saving the new library's entries does not save the calibration.
	/// </para>
	///
	/// <para>
	/// <b>Important:</b> in index-only mode, applying calibration internally rebuilds the
	/// sequence/charge dictionary, which would trigger on-demand fragment reads for every
	/// entry. It is therefore strongly recommended to call this method only on full-load
	/// libraries.
	/// </para>
	/// </summary>
	/// <param name="slope">
	///   Slope of the linear iRT → calibrated RT regression. Typical values: 0.1–10.0.
	///   Must be finite and non-zero: a NaN slope makes every RT NaN, so every RT window
	///   matches, and a zero slope collapses every RT onto the intercept.
	/// </param>
	/// <param name="intercept">
	///   Intercept of the linear iRT → calibrated RT regression (in the same units as the
	///   calibrated RT axis; minutes, matching the format's rt_is_calibrated convention).
	/// </param>
	/// <returns>
	///   A new <see cref="MslLibrary"/> whose precursor index entries have transformed
	///   <c>RetentionTime</c> values in both the primary <see cref="MslIndex"/> and, when present,
	///   the <see cref="ProteoformIndex"/>. The new library has the same <see cref="Header"/>
	///   and <see cref="IsIndexOnly"/> flag as the original.
	/// </returns>
	/// <exception cref="ArgumentOutOfRangeException">
	///   <paramref name="slope"/> is zero or not finite, or <paramref name="intercept"/> is not finite.
	/// </exception>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public MslLibrary WithCalibratedRetentionTimes(double slope, double intercept)
	{
		ThrowIfDisposed();
		if (!double.IsFinite(slope) || slope == 0.0)
			throw new ArgumentOutOfRangeException(nameof(slope), slope,
				"The calibration slope must be a finite, non-zero number.");
		if (!double.IsFinite(intercept))
			throw new ArgumentOutOfRangeException(nameof(intercept), intercept,
				"The calibration intercept must be a finite number.");

		// MslIndex.WithCalibratedRetentionTimes creates a brand-new index with transformed
		// RetentionTime values; the original index (_index) is not modified.
		MslIndex calibratedIndex = _index!.WithCalibratedRetentionTimes(slope, intercept);

		// Also calibrate the proteoform index when present.
		MslProteoformIndex? calibratedProteoformIndex =
			_proteoformIndex?.WithCalibratedRetentionTimes(slope, intercept);

		return new MslLibrary(calibratedIndex, Header, IsIndexOnly, _rawLibrary,
			calibratedProteoformIndex);
	}
	/// <summary>
	/// Merges a set of newly observed spectra into this library and writes the result to disk,
	/// normalising the retention times of incoming entries to the iRT coordinate system already
	/// used by this library.
	///
	/// <para>
	/// <b>Why this belongs in mzLib rather than MetaMorpheus:</b>
	/// The RT normalisation step requires knowledge of the stored iRT values, which live inside
	/// the <see cref="MslLibrary"/> instance. Performing the operation here avoids shipping an
	/// entire loaded library object back to the caller just to thread its RT values through an
	/// external regression.
	/// </para>
	///
	/// <para><b>Algorithm — three sequential steps:</b></para>
	///
	/// <list type="number">
	///   <item>
	///     <term>RT Regression</term>
	///     <description>
	///       For every entry in <paramref name="newSpectra"/> whose <c>(FullSequence, charge)</c>
	///       key is already present in this library, the pair
	///       <c>(observedRT, libraryIrt)</c> is collected as a regression anchor, but only when
	///       both times are real: the observed time is finite and greater than 0 (it is in run
	///       minutes, so 0 or less is never a measurement; a psmtsv file uses -1 for "none"), and
	///       the library time is finite (any sign, since iRT can be negative; NaN means none).
	///       An ordinary-least-squares linear fit is computed:
	///       <code>iRT_predicted = slope × observedRT + intercept</code>
	///       If fewer than <paramref name="minRegressionAnchors"/> anchors are available, the
	///       anchors mix iRT and run-minute entries (<see cref="MslLibraryEntry.RtIsCalibrated"/>),
	///       or the fitted slope or intercept is not finite, the regression cannot be trusted; in
	///       that case the raw observed RT is stored unchanged and
	///       <see cref="MslUpdateResult.RtNormalisationApplied"/> is <see langword="false"/>.
	///       <para>
	///       An incoming spectrum without a real time (null, not finite, or not greater than 0)
	///       never erases a known one: a replacement keeps the original entry's
	///       <see cref="MslLibraryEntry.RetentionTime"/> and <see cref="MslLibraryEntry.RtIsCalibrated"/>,
	///       and a novel entry stores NaN, which means "no retention time".
	///       When one <c>(sequence, charge)</c> arrives more than once, the spectrum is the copy
	///       with the most matched ions (on a tie, one with a real time), and the time is the real
	///       time of the copy with the most ions among those that have one, so a time one copy
	///       measured is not lost because another copy had more ions.
	///       </para>
	///     </description>
	///   </item>
	///   <item>
	///     <term>Merge / selection</term>
	///     <description>
	///       Every entry in the original library is compared against the incoming spectrum for the
	///       same <c>(sequence, charge)</c> key, if one exists. The incoming spectrum replaces the
	///       entry only when it has more matched fragment ions (<c>MatchedFragmentIons.Count</c>
	///       on both sides), so a tie keeps the original library entry. Incoming spectra with no
	///       match in the original library are appended as new entries. This differs from
	///       MetaMorpheus's <c>.msp</c> update (<c>UpdateSpectralLibrary</c>), which compares the
	///       library spectrum's ion count with the PSM's <c>Math.Truncate(Score)</c> and gives a
	///       tie to the search.
	///     </description>
	///   </item>
	///   <item>
	///     <term>Save</term>
	///     <description>
	///       The merged entry list is written atomically to <paramref name="outputPath"/> via
	///       <see cref="Save(string, IReadOnlyList{MslLibraryEntry})"/>. No partial file is left
	///       on disk if the write fails.
	///     </description>
	///   </item>
	/// </list>
	///
	/// <para>
	/// <b>Source-type flag:</b> entries that were present in the original library and are kept
	/// unchanged retain their original <see cref="MslFormat.SourceType"/>. Entries that are
	/// replaced by or newly added from the incoming spectra are tagged
	/// <see cref="MslFormat.SourceType.Empirical"/>. When RT normalisation was applied, their
	/// observed RT is mapped onto the scale the anchor entries hold, which is iRT
	/// (<see cref="MslLibraryEntry.RtIsCalibrated"/> = <see langword="false"/>) or run minutes
	/// (<see langword="true"/>). A replacement keeps the flag of the entry it replaces; a novel
	/// entry takes the anchors' flag. When normalisation was not applied, the raw run RT in minutes
	/// is stored and <see cref="MslLibraryEntry.RtIsCalibrated"/> is <see langword="true"/>, so
	/// readers can tell the two apart. Normalisation is not applied when there are fewer than
	/// <paramref name="minRegressionAnchors"/> anchors, or when the anchors are on different scales
	/// (some iRT, some minutes), because a line fitted across two scales is meaningless.
	/// </para>
	///
	/// <para>
	/// <b>What a replacement keeps:</b> the fields that belong to the peptide and its protein,
	/// which a better spectrum does not change: ion mobility, protein accession, protein name,
	/// gene name, proteotypic, decoy and entrapment flags, and molecule type. The fields that
	/// describe the replaced spectrum's evidence and acquisition are reset to unknown, because
	/// the incoming <see cref="LibrarySpectrum"/> carries none of them and copying the old values
	/// would mislabel the new spectrum: <see cref="MslLibraryEntry.QValue"/> (NaN),
	/// <see cref="MslLibraryEntry.DissociationType"/> (Unknown) and
	/// <see cref="MslLibraryEntry.Nce"/> (0).
	/// </para>
	///
	/// <para>
	/// <b>Retention-time status:</b> this method checks no evidence, so an entry whose time it
	/// writes (a replacement with an incoming time, or a novel entry) gets
	/// <see cref="MslFormat.RetentionTimeStatus.None"/>. An entry whose time it keeps (a retained
	/// entry, or a replacement whose spectrum has no time) keeps its
	/// <see cref="MslLibraryEntry.RtStatus"/> and <see cref="MslLibraryEntry.RtStruckByPrediction"/>.
	/// </para>
	///
	/// <para><b>Thread safety:</b> this method is safe to call from any thread as long as no
	/// concurrent write to <paramref name="outputPath"/> is in progress.</para>
	/// </summary>
	/// <param name="newSpectra">
	///   Spectra observed in the current search run. Must not be <see langword="null"/>.
	///   May be empty, in which case the output is a verbatim copy of this library.
	///   The <see cref="LibrarySpectrum.MatchedFragmentIons"/> collection is used both as the
	///   fragment data for replacement entries and as the ion count for the keep/replace decision.
	/// </param>
	/// <param name="outputPath">
	///   Destination file path for the updated .msl file. Created or overwritten. The parent
	///   directory must exist. Must not be <see langword="null"/>.
	/// </param>
	/// <param name="minRegressionAnchors">
	///   Minimum number of sequence/charge overlapping entries required before the linear
	///   RT regression is trusted and applied. Defaults to 5. Must be ≥ 2; values below 2 are
	///   clamped to 2 (a line requires at least two points).
	/// </param>
	/// <returns>
	///   An <see cref="MslUpdateResult"/> summarising the regression parameters, the count of
	///   replaced/retained/added entries, and whether normalisation was applied.
	/// </returns>
	/// <exception cref="ArgumentNullException">
	///   <paramref name="newSpectra"/> or <paramref name="outputPath"/> is <see langword="null"/>.
	/// </exception>
	/// <exception cref="ArgumentException">
	///   A spectrum in <paramref name="newSpectra"/> cannot be converted to a .msl entry
	///   (null, empty sequence, charge or m/z not positive). Thrown before anything is written.
	/// </exception>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	/// <exception cref="IOException">An I/O error occurred while writing the file.</exception>
	public MslUpdateResult UpdateAndSave(
		IReadOnlyList<LibrarySpectrum> newSpectra,
		string outputPath,
		int minRegressionAnchors = 5)
	{
		ArgumentNullException.ThrowIfNull(newSpectra);
		ArgumentNullException.ThrowIfNull(outputPath);
		ThrowIfDisposed();

		// Refuse an unconvertible spectrum up front, by its position, rather than failing
		// later on the null that FromLibrarySpectrum returns for it.
		for (int i = 0; i < newSpectra.Count; i++)
			_ = MslWriter.ConvertForWrite(newSpectra[i], i, nameof(newSpectra));

		// Clamp: a linear regression requires at least 2 points.
		if (minRegressionAnchors < 2)
			minRegressionAnchors = 2;

		// ── Step 0: index incoming spectra by (FullSequence, ChargeState) ──────────
		// We use a dictionary so both the regression pass and the merge pass are O(1) per lookup.
		// When duplicates exist in newSpectra (same sequence+charge observed in multiple files)
		// we keep the one with the most matched fragment ions — mirroring MetaMorpheus behaviour;
		// on a tie, a copy with a real observed time beats one without.
		// The time is chosen separately from the spectrum: it is the real observed time of the
		// copy with the most ions among the copies that have one. So a copy kept for its ions but
		// lacking a time does not throw away a time another copy measured.
		var incoming = new Dictionary<(string Sequence, int Charge), LibrarySpectrum>(
			newSpectra.Count, SequenceChargeComparer.Instance);
		var incomingTimes = new Dictionary<(string Sequence, int Charge), (double Minutes, int Ions)>(
			newSpectra.Count, SequenceChargeComparer.Instance);

		foreach (LibrarySpectrum s in newSpectra)
		{
			var key = (s.Sequence, s.ChargeState);
			int ions = s.MatchedFragmentIons.Count;
			bool timed = TryGetObservedMinutes(s, out double minutes);

			if (!incoming.TryGetValue(key, out LibrarySpectrum? existing)
				|| ions > existing.MatchedFragmentIons.Count
				|| (ions == existing.MatchedFragmentIons.Count && timed && !TryGetObservedMinutes(existing, out _)))
			{
				incoming[key] = s;
			}

			if (timed && (!incomingTimes.TryGetValue(key, out var bestTime) || ions > bestTime.Ions))
				incomingTimes[key] = (minutes, ions);
		}

		// ── Step 1: RT regression ─────────────────────────────────────────────
		// Collect (observedRT, libraryIrt) anchor pairs for entries that overlap between
		// this library and the incoming spectrum set.
		var anchorsObservedRt = new List<double>(incoming.Count);
		var anchorsLibraryIrt = new List<double>(incoming.Count);

		// The regression maps observed RT onto whatever scale the anchors hold, which is iRT
		// (RtIsCalibrated = false) or run minutes (true). Record it so new entries are flagged
		// with that scale, not assumed to be iRT.
		bool anyAnchorOnIrt = false;
		bool anyAnchorInMinutes = false;

		foreach (var (key, spectrum) in incoming)
		{
			// Only a pair of real times is an anchor; a missing time must not pull the line.
			if (TryGetEntry(key.Sequence, key.Charge, out MslLibraryEntry? libEntry)
				&& libEntry is not null
				&& incomingTimes.TryGetValue(key, out var anchorTime)
				&& double.IsFinite(libEntry.RetentionTime))
			{
				anchorsObservedRt.Add(anchorTime.Minutes);
				anchorsLibraryIrt.Add(libEntry.RetentionTime);
				if (libEntry.RtIsCalibrated) anyAnchorInMinutes = true;
				else anyAnchorOnIrt = true;
			}
		}

		// Anchors on two different scales make the fitted line meaningless: do not normalise.
		bool anchorsAgree = !(anyAnchorOnIrt && anyAnchorInMinutes);
		bool anchorScaleIsMinutes = anyAnchorInMinutes;
		bool rtNormalisationApplied = anchorsObservedRt.Count >= minRegressionAnchors && anchorsAgree;
		double rtSlope = 1.0;
		double rtIntercept = 0.0;

		if (rtNormalisationApplied)
		{
			(rtSlope, rtIntercept) = ComputeOlsRegression(anchorsObservedRt, anchorsLibraryIrt);

			// A degenerate fit (e.g. every anchor at one observed time) is not a normalisation.
			if (!double.IsFinite(rtSlope) || !double.IsFinite(rtIntercept))
			{
				rtNormalisationApplied = false;
				rtSlope = 1.0;
				rtIntercept = 0.0;
			}
		}

		// ── Step 2: merge ─────────────────────────────────────────────────────
		// Walk every entry already in this library and decide whether to keep the original
		// or replace it with the incoming spectrum.  Novel incoming entries are appended at
		// the end so that the output is a proper superset of this library.
		var mergedEntries = new List<MslLibraryEntry>(PrecursorCount + incoming.Count);

		int retained = 0;
		int replaced = 0;
		int added = 0;

		// Track which incoming keys we consumed so we know what to append afterwards.
		var consumedKeys = new HashSet<(string, int)>(incoming.Count);

		foreach (MslLibraryEntry originalEntry in GetAllEntries(includeDecoys: true))
		{
			var key = (originalEntry.FullSequence, originalEntry.ChargeState);

			if (incoming.TryGetValue(key, out LibrarySpectrum? newSpectrum))
			{
				consumedKeys.Add(key);

				int originalFragmentCount = originalEntry.MatchedFragmentIons.Count;
				int newFragmentCount = newSpectrum.MatchedFragmentIons.Count;

				if (newFragmentCount > originalFragmentCount)
				{
					// The incoming spectrum has more matched ions — prefer it.
					MslLibraryEntry replacement = MslLibraryEntry.FromLibrarySpectrum(newSpectrum)!;
					if (incomingTimes.TryGetValue(key, out var replacementTime))
					{
						replacement.RetentionTime = NormaliseRt(replacementTime.Minutes,
																  rtSlope, rtIntercept,
																  rtNormalisationApplied);
						// Normalised RT is on the original entry's scale; otherwise it is raw run minutes.
						replacement.RtIsCalibrated = rtNormalisationApplied ? originalEntry.RtIsCalibrated : true;
						// RtStatus stays None: the original's status described the time just replaced,
						// and this method checks no evidence for the new one.
					}
					else
					{
						// No incoming time: never overwrite a known time with a missing one.
						replacement.RetentionTime = originalEntry.RetentionTime;
						replacement.RtIsCalibrated = originalEntry.RtIsCalibrated;
						// The time is kept, so what is known about it is kept too.
						replacement.RtStatus = originalEntry.RtStatus;
						replacement.RtStruckByPrediction = originalEntry.RtStruckByPrediction;
					}
					replacement.Source = MslFormat.SourceType.Empirical;

					// Preserve rich metadata that LibrarySpectrum cannot carry: what belongs to the
					// peptide and its protein survives a better spectrum. QValue, DissociationType
					// and Nce describe the replaced spectrum's evidence and acquisition, so they
					// stay at their unknown defaults (NaN, Unknown, 0) rather than mislabel the new one.
					replacement.IonMobility = originalEntry.IonMobility;
					replacement.ProteinAccession = originalEntry.ProteinAccession;
					replacement.ProteinName = originalEntry.ProteinName;
					replacement.GeneName = originalEntry.GeneName;
					replacement.IsProteotypic = originalEntry.IsProteotypic;
					replacement.IsDecoy = originalEntry.IsDecoy;
					replacement.IsEntrapment = originalEntry.IsEntrapment;
					replacement.MoleculeType = originalEntry.MoleculeType;

					mergedEntries.Add(replacement);
					replaced++;
				}
				else
				{
					// Original library entry is at least as good — keep it.
					mergedEntries.Add(originalEntry);
					retained++;
				}
			}
			else
			{
				// No incoming spectrum for this sequence/charge — always keep the original.
				mergedEntries.Add(originalEntry);
				retained++;
			}
		}

		// Append novel entries (incoming spectra not present in the original library).
		foreach (var (key, newSpectrum) in incoming)
		{
			if (consumedKeys.Contains(key))
				continue;

			MslLibraryEntry novel = MslLibraryEntry.FromLibrarySpectrum(newSpectrum)!;
			if (incomingTimes.TryGetValue(key, out var novelTime))
			{
				novel.RetentionTime = NormaliseRt(novelTime.Minutes,
														  rtSlope, rtIntercept,
														  rtNormalisationApplied);
				novel.RtIsCalibrated = rtNormalisationApplied ? anchorScaleIsMinutes : true;
			}
			else
			{
				// No incoming time: the entry has none (NaN), not an invented NormaliseRt(0).
				novel.RetentionTime = double.NaN;
				novel.RtIsCalibrated = false;
			}
			novel.Source = MslFormat.SourceType.Empirical;

			mergedEntries.Add(novel);
			added++;
		}

		// ── Step 3: save ──────────────────────────────────────────────────────
		Save(outputPath, mergedEntries);

		return new MslUpdateResult(
			OutputPath: outputPath,
			AnchorCount: anchorsObservedRt.Count,
			RtNormalisationApplied: rtNormalisationApplied,
			RtSlope: rtSlope,
			RtIntercept: rtIntercept,
			RetainedCount: retained,
			ReplacedCount: replaced,
			AddedCount: added);
	}

	/// <summary>
	/// Updates the library's retention times from one dataset's identifications and writes the result to
	/// <paramref name="outputPath"/>. Only times and their status change; spectra are untouched.
	///
	/// <para>
	/// <b>Each run</b> is calibrated onto the iRT scale on its own, never pooled with the dataset's other runs:
	/// about 1,000 unmodified peptides of 7-30 residues, chosen by a fixed rule (length bins x thirds of the
	/// run, then by SHA-256 of the sequence, so runs pick the same peptides), are fitted against their
	/// predicted iRT with <see cref="Chromatography.RetentionTimeCalibration.IrtCalibration"/>. Library times are
	/// never used as anchors, so a wrong stored time cannot bend the calibration that judges new evidence.
	/// A run with fewer than <see cref="MslRetentionTimeUpdateOptions.MinimumAnchors"/> anchors, or a residual
	/// SD above <see cref="MslRetentionTimeUpdateOptions.MaxResidualSd"/>, contributes no times.
	/// </para>
	///
	/// <para>
	/// <b>Each run gives at most one time per precursor</b> (full sequence and charge), the median of its
	/// identification times, converted to iRT. None is taken from a double peak or a streak, from the void at
	/// the start of the run, from outside the calibrated range, or from a third of the run the calibration
	/// does not fit well. The dataset's time is the median over its runs.
	/// </para>
	///
	/// <para>
	/// <b>Against the stored time</b>, with its <see cref="MslLibraryEntry.RtStatus"/>:
	/// <list type="bullet">
	///   <item>No measured time: the dataset's time fills it (observed once). A time from a single run that
	///   the prediction disagrees with is stored as measured but challenged, with
	///   <see cref="MslLibraryEntry.RtStruckByPrediction"/> set: the prediction is its first strike.</item>
	///   <item>Agrees (within <see cref="MslRetentionTimeUpdateOptions.AgreementTolerance"/>): confirmed. The
	///   first confirmation stores the mean of the two times; a confirmed time is kept.</item>
	///   <item>Strongly disagrees (beyond <see cref="MslRetentionTimeUpdateOptions.StrongDisagreement"/>): an
	///   observed-once or confirmed time is kept and challenged; a challenged time is replaced (the second
	///   strike). A stored time far from the prediction (more than
	///   <see cref="MslRetentionTimeUpdateOptions.TiebreakFarFromPrediction"/>, 15 iRT by default) gives way at once
	///   to a new one close to it (within <see cref="MslRetentionTimeUpdateOptions.TiebreakNearPrediction"/>, 5).</item>
	///   <item>In between: inconclusive, no change.</item>
	/// </list>
	/// A single-run time that disagrees with the stored time must agree with the prediction to count. A dataset
	/// whose times disagree with more than <see cref="MslRetentionTimeUpdateOptions.DatasetDisagreementLimit"/>
	/// of the measured times they overlap only confirms: it fills and challenges nothing.
	/// </para>
	///
	/// <para>
	/// <b>The caller must feed each dataset once.</b> The library does not record which dataset a time came
	/// from, so a dataset fed twice, or a re-deposit of the same raw files, would confirm its own times. Skip
	/// a dataset whose runs duplicate an earlier one's.
	/// </para>
	///
	/// <para>
	/// Precursors are matched to entries by exact full sequence and charge (decoy entries are not updated);
	/// a precursor not in the library is counted and ignored. A changed entry gets
	/// <see cref="MslLibraryEntry.RtIsCalibrated"/> = false (the time is iRT), and a predicted entry becomes
	/// <see cref="MslFormat.SourceType.EmpiricalRefined"/>. This library is not modified.
	/// </para>
	///
	/// <para>
	/// <b>Stored times must be iRT.</b> A target entry whose measured time (status other than none) is in run
	/// minutes (<see cref="MslLibraryEntry.RtIsCalibrated"/> = true) is refused before anything is predicted or
	/// written: no calibration can map a library's minutes onto iRT, and comparing, averaging or keeping them as
	/// iRT would change their meaning. A time in minutes with no status is not a measured time here: it is never
	/// compared, and the first accepted time replaces it with iRT.
	/// </para>
	/// </summary>
	/// <param name="runs">Every run of one dataset, each with its confident identifications.</param>
	/// <param name="predictIrt">
	///   Predicted iRT (for example Prosit 2025 through Koina) for each full sequence given, in the same
	///   order; NaN where there is none. Called at most twice. An exception it throws propagates, and nothing
	///   is written; to carry on through an outage, return NaN (runs without enough anchors then contribute
	///   nothing). Three options are fitted to Prosit 2025 iRT by default: the length corrections
	///   (<see cref="MslRetentionTimeUpdateOptions.PredictionOffsetByLength"/>) and the tiebreak thresholds
	///   (<see cref="MslRetentionTimeUpdateOptions.TiebreakFarFromPrediction"/>,
	///   <see cref="MslRetentionTimeUpdateOptions.TiebreakNearPrediction"/>). With another predictor, set them for it;
	///   for ChronologerPtm on the Biognosys kit's iRT, pass <see cref="MslRetentionTimeUpdateOptions.ChronologerPtmIrt"/>.
	/// </param>
	/// <param name="outputPath">Destination of the updated library. Created or overwritten.</param>
	/// <param name="predictLongPeptideIrt">
	///   Optional predicted iRT for unmodified peptides of 31-50 residues, beyond Prosit's limit (for example
	///   Chronologer mapped onto the iRT scale); used only to check a single-run time.
	/// </param>
	/// <param name="options">Thresholds; the defaults are the tested values.</param>
	/// <returns>What changed, and a report for each run.</returns>
	/// <exception cref="ArgumentNullException">
	///   <paramref name="runs"/>, <paramref name="predictIrt"/> or <paramref name="outputPath"/> is null.
	/// </exception>
	/// <exception cref="ArgumentException">A run, its name or identifications, or an identification's sequence is null.</exception>
	/// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
	/// <exception cref="InvalidOperationException">
	///   A target entry's measured time is in run minutes, or a predictor returned null or the wrong number of values.
	/// </exception>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public MslRetentionTimeUpdateResult UpdateRetentionTimesAndSave(
		IReadOnlyList<MslRunObservations> runs,
		Func<IReadOnlyList<string>, IReadOnlyList<double>> predictIrt,
		string outputPath,
		Func<IReadOnlyList<string>, IReadOnlyList<double>>? predictLongPeptideIrt = null,
		MslRetentionTimeUpdateOptions? options = null)
	{
		ThrowIfDisposed();
		ArgumentNullException.ThrowIfNull(runs);
		ArgumentNullException.ThrowIfNull(predictIrt);
		ArgumentNullException.ThrowIfNull(outputPath);
		options ??= new MslRetentionTimeUpdateOptions();
		ValidateRetentionTimeOptions(options);

		for (int r = 0; r < runs.Count; r++)
		{
			MslRunObservations? run = runs[r];
			if (run is null || run.RunName is null || run.Psms is null)
				throw new ArgumentException($"runs[{r}] is null or has a null name or identification list.", nameof(runs));
			foreach (MslRunPsm? psm in run.Psms)
				if (psm is null || psm.FullSequence is null || psm.BaseSequence is null)
					throw new ArgumentException($"runs[{r}] ('{run.RunName}') has a null identification or sequence.", nameof(runs));
		}

		List<MslLibraryEntry> entries = GetAllEntries().ToList();
		var (updated, result) = MslRetentionTimeUpdater.Update(entries, runs, predictIrt, predictLongPeptideIrt, options, outputPath);
		Save(outputPath, updated);
		return result;
	}

	private static void ValidateRetentionTimeOptions(MslRetentionTimeUpdateOptions o)
	{
		static void Positive(double value, string name)
		{
			if (!double.IsFinite(value) || value <= 0)
				throw new ArgumentOutOfRangeException(nameof(MslRetentionTimeUpdateOptions), value, $"{name} must be a positive number.");
		}

		if (o.AnchorsPerRun < 1)
			throw new ArgumentOutOfRangeException(nameof(MslRetentionTimeUpdateOptions), o.AnchorsPerRun, "AnchorsPerRun must be at least 1.");
		if (o.MinimumAnchors < 3)
			throw new ArgumentOutOfRangeException(nameof(MslRetentionTimeUpdateOptions), o.MinimumAnchors, "MinimumAnchors must be at least 3.");
		Positive(o.MaxResidualSd, nameof(o.MaxResidualSd));
		Positive(o.AgreementTolerance, nameof(o.AgreementTolerance));
		Positive(o.StrongDisagreement, nameof(o.StrongDisagreement));
		Positive(o.PredictionTolerance, nameof(o.PredictionTolerance));
		Positive(o.LongPeptidePredictionTolerance, nameof(o.LongPeptidePredictionTolerance));
		Positive(o.DoublePeakGap, nameof(o.DoublePeakGap));
		Positive(o.StreakSpan, nameof(o.StreakSpan));
		if (o.StrongDisagreement < o.AgreementTolerance)
			throw new ArgumentOutOfRangeException(nameof(MslRetentionTimeUpdateOptions), o.StrongDisagreement,
				"StrongDisagreement must be at least AgreementTolerance.");
		if (!(o.DatasetDisagreementLimit > 0 && o.DatasetDisagreementLimit <= 1))
			throw new ArgumentOutOfRangeException(nameof(MslRetentionTimeUpdateOptions), o.DatasetDisagreementLimit,
				"DatasetDisagreementLimit must be in (0, 1].");
		if (!(o.VoidFraction >= 0 && o.VoidFraction < 1))
			throw new ArgumentOutOfRangeException(nameof(MslRetentionTimeUpdateOptions), o.VoidFraction,
				"VoidFraction must be in [0, 1).");
		if (o.PredictionOffsetByLength is null || o.PredictionOffsetByLength.Count != 5 || !o.PredictionOffsetByLength.All(double.IsFinite))
			throw new ArgumentOutOfRangeException(nameof(MslRetentionTimeUpdateOptions), o.PredictionOffsetByLength?.Count,
				"PredictionOffsetByLength must hold five finite values, one per length bin (7-10, 11-15, 16-20, 21-25, 26-30 residues).");
		Positive(o.TiebreakFarFromPrediction, nameof(o.TiebreakFarFromPrediction));
		Positive(o.TiebreakNearPrediction, nameof(o.TiebreakNearPrediction));
		if (o.TiebreakNearPrediction >= o.TiebreakFarFromPrediction)
			throw new ArgumentOutOfRangeException(nameof(MslRetentionTimeUpdateOptions), o.TiebreakNearPrediction,
				"TiebreakNearPrediction must be less than TiebreakFarFromPrediction.");
	}

	// ── Private helpers for UpdateAndSave ────────────────────────────────────

	/// <summary>
	/// Ordinary least-squares linear regression: fits <c>y = slope × x + intercept</c>.
	/// Both lists must have the same length ≥ 2; callers are responsible for the precondition.
	/// </summary>
	/// <returns>A <c>(slope, intercept)</c> value tuple.</returns>
	private static (double slope, double intercept) ComputeOlsRegression(
		List<double> x, List<double> y)
	{
		int n = x.Count;

		// Running sums for the closed-form OLS solution.
		double sumX = 0.0;
		double sumY = 0.0;
		double sumXY = 0.0;
		double sumX2 = 0.0;

		for (int i = 0; i < n; i++)
		{
			sumX += x[i];
			sumY += y[i];
			sumXY += x[i] * y[i];
			sumX2 += x[i] * x[i];
		}

		double denominator = n * sumX2 - sumX * sumX;

		// Guard: if all observed RT values are identical the denominator is zero and there is no
		// line. Return NaN so the caller reports the normalisation as not applied. (An identity
		// line here used to be reported as applied, so raw minutes were stored labelled as the
		// anchors' scale.)
		if (Math.Abs(denominator) < double.Epsilon)
			return (slope: double.NaN, intercept: double.NaN);

		double slope = (n * sumXY - sumX * sumY) / denominator;
		double intercept = (sumY - slope * sumX) / n;

		return (slope, intercept);
	}

	/// <summary>
	/// Applies the linear RT → iRT transform when normalisation is active, or returns the raw
	/// observed retention time unchanged when it is not.
	/// </summary>
	[System.Runtime.CompilerServices.MethodImpl(
		System.Runtime.CompilerServices.MethodImplOptions.AggressiveInlining)]
	private static double NormaliseRt(double observedRt, double slope, double intercept,
									   bool apply)
		=> apply ? slope * observedRt + intercept : observedRt;

	/// <summary>
	/// The spectrum's observed retention time when it is a real measurement: finite and greater
	/// than 0. It is in run minutes, so 0 or less is never measured (a psmtsv file writes -1 for
	/// "none"), and a null or NaN time means none.
	/// </summary>
	private static bool TryGetObservedMinutes(LibrarySpectrum spectrum, out double minutes)
	{
		minutes = spectrum.RetentionTime ?? double.NaN;
		return double.IsFinite(minutes) && minutes > 0.0;
	}


	// ────────────────────────────────────────────────────────────────────────────
	// Helper: IEqualityComparer for (string, int) tuples that delegates the string
	// comparison to StringComparer.Ordinal.  Placed as a private nested class so it
	// lives next to the code that uses it without polluting the public API.
	// ────────────────────────────────────────────────────────────────────────────
	private sealed class SequenceChargeComparer : IEqualityComparer<(string Sequence, int Charge)>
	{
		public static readonly SequenceChargeComparer Instance = new();

		public bool Equals((string Sequence, int Charge) x, (string Sequence, int Charge) y)
			=> x.Charge == y.Charge
			   && StringComparer.Ordinal.Equals(x.Sequence, y.Sequence);

		public int GetHashCode((string Sequence, int Charge) obj)
			=> HashCode.Combine(StringComparer.Ordinal.GetHashCode(obj.Sequence), obj.Charge);
	}

	// ── Elution group access ──────────────────────────────────────────────────

	/// <summary>
	/// Returns all <see cref="MslPrecursorIndexEntry"/> values that belong to the given
	/// elution group, i.e. all charge states and modification forms of a single peptide that
	/// were assigned to the same <see cref="MslPrecursorIndexEntry.ElutionGroupId"/>.
	///
	/// <para>
	/// The span is backed by a defensive copy allocated per call; it is therefore safe to
	/// retain across subsequent queries. The allocation is one
	/// <see cref="MslPrecursorIndexEntry"/> array per call; this is acceptable because elution
	/// group lookups are not on the microsecond hot path.
	/// </para>
	/// </summary>
	/// <param name="elutionGroupId">
	///   The elution group identifier assigned during library construction. All precursors
	///   sharing a stripped sequence receive the same identifier.
	/// </param>
	/// <returns>
	///   A <see cref="ReadOnlySpan{T}"/> of all matching index entries. Empty span when no
	///   precursors carry the given <paramref name="elutionGroupId"/>.
	/// </returns>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public ReadOnlySpan<MslPrecursorIndexEntry> GetElutionGroup(int elutionGroupId)
	{
		ThrowIfDisposed();
		return _index!.GetElutionGroup(elutionGroupId);
	}

	// ── Fragment prediction façade ────────────────────────────────────────────

	/// <summary>
	/// Predicts fragment ions for all eligible entries using a caller-supplied prediction
	/// function, then writes the results back into those entries in-place.
	///
	/// The prediction function receives the list of eligible entries and returns a dictionary
	/// mapping each entry's Name to its predicted LibrarySpectrum, for example a wrapper
	/// around a Koina fragment-intensity model from PredictionClients:
	///
	///   library.PredictFragments(entries => PredictWithMyModel(entries));
	///
	/// <para>
	/// The predicted fragments live only in the in-memory entries: nothing is written to disk
	/// until the caller writes the entries (<see cref="MslWriter.Write"/> or <see cref="Save"/>).
	/// </para>
	///
	/// <para>
	/// An index-only library is refused. There the entries are cached copies, and eviction
	/// would discard the predictions while the call reported success. Load the library in
	/// full (<see cref="Load"/>) to predict into it.
	/// </para>
	/// </summary>
	/// <param name="predict">
	///   Function that accepts a read-only list of MslLibraryEntry and returns a dictionary
	///   from Name to LibrarySpectrum. Only entries present in the dictionary are updated.
	/// </param>
	/// <returns>The number of entries whose MatchedFragmentIons list was successfully populated.</returns>
	/// <exception cref="InvalidOperationException">This library was opened index-only.</exception>
	/// <exception cref="ObjectDisposedException">This instance has been disposed.</exception>
	public int PredictFragments(
		Func<IReadOnlyList<MslLibraryEntry>, Dictionary<string, LibrarySpectrum>> predict)
	{
		ThrowIfDisposed();
		ArgumentNullException.ThrowIfNull(predict);
		if (IsIndexOnly)
			throw new InvalidOperationException(
				"PredictFragments needs a fully loaded library: this one was opened index-only, where " +
				"predictions would go into cached entries that eviction discards. Open it with MslLibrary.Load.");

		var eligible = GetAllEntries(includeDecoys: true)
			.Where(e => e.Source == MslFormat.SourceType.Predicted && e.MatchedFragmentIons.Count == 0)
			.ToList();

		if (eligible.Count == 0)
			return 0;

		Dictionary<string, LibrarySpectrum> predicted = predict(eligible);

		if (predicted.Count == 0)
			return 0;

		var entryByKey = eligible.ToDictionary(e => e.Name);
		int updatedCount = 0;

		foreach (var (key, spectrum) in predicted)
		{
			if (!entryByKey.TryGetValue(key, out MslLibraryEntry? entry))
				continue;

			var convertedFragments = spectrum.MatchedFragmentIons
				.Select(ion => new MslFragmentIon
				{
					Mz = (float)ion.Mz,
					Intensity = (float)ion.Intensity,
					ProductType = ion.NeutralTheoreticalProduct.ProductType,
					SecondaryProductType = ion.NeutralTheoreticalProduct.SecondaryProductType,
					SecondaryFragmentNumber = ion.NeutralTheoreticalProduct.SecondaryFragmentNumber,
					FragmentNumber = ion.NeutralTheoreticalProduct.FragmentNumber,
					ResiduePosition = ion.NeutralTheoreticalProduct.ResiduePosition,
					Charge = ion.Charge,
					NeutralLoss = ion.NeutralTheoreticalProduct.NeutralLoss,
					ExcludeFromQuant = false
				})
				.ToList();

			// Fix 8b: only count as updated when the model returned at least one fragment.
			// An empty prediction leaves the entry eligible for re-prediction on the next
			// call, so we do not assign MatchedFragmentIons or increment the counter.
			if (convertedFragments.Count > 0)
			{
				entry.MatchedFragmentIons = convertedFragments;
				entry.Source = MslFormat.SourceType.Predicted;
				updatedCount++;
			}
		}

		return updatedCount;
	}

	// ── IDisposable ───────────────────────────────────────────────────────────

	/// <summary>
	/// Releases all resources held by this <see cref="MslLibrary"/> instance.
	///
	/// <para>
	/// In <b>full-load mode</b>: clears the LRU entry cache inside <see cref="MslIndex"/> and
	/// prevents further queries. No file handle is involved.
	/// </para>
	///
	/// <para>
	/// In <b>index-only mode</b>: additionally closes and releases the
	/// <see cref="System.IO.FileStream"/> that backs on-demand fragment reads. On Windows this
	/// is necessary to allow the file to be moved, deleted, or written by other processes.
	/// </para>
	///
	/// <para>
	/// <b>Idempotent:</b> safe to call multiple times. Subsequent calls after the first are
	/// silently ignored.
	/// </para>
	///
	/// <para>
	/// After disposal, all public methods except <see cref="Dispose"/> throw
	/// <see cref="ObjectDisposedException"/>.
	/// </para>
	/// </summary>
	public void Dispose()
	{
		if (_disposed)
			return;

		_disposed = true;

		// Dispose the index first to clear the LRU cache and mark it unusable.
		// The index holds a reference to the entry-loader delegate which may close over
		// _rawLibrary; we therefore dispose _rawLibrary after the index.
		_index?.Dispose();
		_index = null;

		// In index-only mode, dispose the raw data container, which closes the FileStream.
		// This is safe to call even if _rawLibrary was never used after index construction
		// because MslLibraryData.Dispose is itself idempotent.
		_rawLibrary?.Dispose();

		// MslProteoformIndex holds no unmanaged resources (no file handles, no pooled
		// buffers), so it does not implement IDisposable. No explicit cleanup needed.
	}
	/// <summary>
	/// Creates a fully in-memory <see cref="MslLibrary"/> from a pre-built
	/// <see cref="MslIndex"/> and a synthetic header. Intended for use by
	/// <see cref="MslConverter"/> when constructing a library from text-format
	/// sources (MSP, pDeep, ms2pip) without writing a binary file to disk.
	///
	/// <para>
	/// The returned library is identical in behavior to one produced by
	/// <see cref="Load"/>: <see cref="IsIndexOnly"/> is <see langword="false"/>,
	/// no <see cref="System.IO.FileStream"/> is held, and all query APIs are
	/// immediately available.
	/// </para>
	/// </summary>
	/// <param name="index">Fully constructed index. Ownership is transferred.</param>
	/// <param name="header">Synthetic header describing the in-memory content.</param>
	/// <returns>A fully populated in-memory <see cref="MslLibrary"/>.</returns>
	internal static MslLibrary CreateInMemory(MslIndex index, MslFileHeader header)
		=> new MslLibrary(index, header, isIndexOnly: false, rawLibrary: null, proteoformIndex: null);
}
/// <summary>
/// Diagnostic summary returned by <see cref="MslLibrary.UpdateAndSave"/>.
/// All counts and regression parameters refer to the single call that produced this result.
/// </summary>
/// <param name="OutputPath">Absolute path of the .msl file written by the update operation.</param>
/// <param name="AnchorCount">
///   Number of <c>(sequence, charge)</c> pairs that were present in both the original library
///   and the incoming spectrum set and therefore served as regression anchors. Zero if no
///   overlap was found.
/// </param>
/// <param name="RtNormalisationApplied">
///   <see langword="true"/> when the regression was computed and applied to incoming entries;
///   <see langword="false"/> when there were too few anchors (below the
///   <c>minRegressionAnchors</c> threshold), or the anchors were on different RT scales,
///   and raw RT values were stored instead.
/// </param>
/// <param name="RtSlope">
///   Slope of the fitted <c>iRT = slope × observedRT + intercept</c> line.
///   Equal to 1.0 when <see cref="RtNormalisationApplied"/> is <see langword="false"/>.
/// </param>
/// <param name="RtIntercept">
///   Intercept of the fitted line (in the same units as the library's stored iRT values).
///   Equal to 0.0 when <see cref="RtNormalisationApplied"/> is <see langword="false"/>.
/// </param>
/// <param name="RetainedCount">
///   Number of original library entries kept without replacement (either because no incoming
///   spectrum matched their key, or because the original had at least as many fragment ions).
/// </param>
/// <param name="ReplacedCount">
///   Number of original library entries replaced by a higher-ion-count incoming spectrum.
/// </param>
/// <param name="AddedCount">
///   Number of incoming entries appended to the library because their
///   <c>(sequence, charge)</c> key was not already present in the original library.
/// </param>
public sealed record MslUpdateResult(
	string OutputPath,
	int AnchorCount,
	bool RtNormalisationApplied,
	double RtSlope,
	double RtIntercept,
	int RetainedCount,
	int ReplacedCount,
	int AddedCount)
{
	/// <summary>
	/// Total number of entries in the updated library
	/// (<see cref="RetainedCount"/> + <see cref="ReplacedCount"/> + <see cref="AddedCount"/>).
	/// </summary>
	public int TotalCount => RetainedCount + ReplacedCount + AddedCount;

	/// <inheritdoc/>
	public override string ToString()
		=> $"MslUpdateResult: {TotalCount} entries written to '{OutputPath}' "
		 + $"(retained={RetainedCount}, replaced={ReplacedCount}, added={AddedCount}); "
		 + (RtNormalisationApplied
			   ? $"RT normalised: slope={RtSlope:F6}, intercept={RtIntercept:F4} ({AnchorCount} anchors)"
			   : $"RT normalisation skipped (only {AnchorCount} anchors, threshold not met)");
}