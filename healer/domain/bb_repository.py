"""
Centralized repository for building blocks with lazy loading and caching.
"""

from __future__ import annotations

import logging
import os
import tomllib
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Set

from rdkit.Chem import SDMolSupplier

from healer.domain.building_block import BuildingBlock
from healer.domain.reaction_template import ReactionTemplate21
from healer.utils.fingerprints import get_fingerprint_generator
from healer.utils.progress import progress_bar

logger = logging.getLogger(__name__)


_BB_DATA_DIR = Path(__file__).parent.parent / "data" / "buildingblocks"
_TEST_BB_PATH = _BB_DATA_DIR / "test_100_bb_processed.sdf"


@dataclass(frozen=True)
class Library:
    """A building block library listed in the data config."""

    key: str
    label: str
    path: str


def load_libraries() -> Dict[str, Library]:
    """
    Load the building block libraries from the data config.

    The config is the TOML file named by HEALER_DATA_CONFIG, with one table per
    library. Its key is the table name; ``path`` is required and is resolved
    against the config's folder when relative; ``label`` defaults to the key.
    The bundled test set is always appended as "test".

    Returns:
        Libraries by key, in config order.

    Raises:
        FileNotFoundError: if HEALER_DATA_CONFIG names a missing file.
        ValueError: if the config cannot be parsed or an entry is invalid.
    """
    libraries: Dict[str, Library] = {}
    config = os.getenv("HEALER_DATA_CONFIG")
    if config:
        libraries.update(_read_data_config(Path(config).expanduser()))
    elif os.getenv("HEALER_DATA_DIR"):
        warnings.warn(
            "HEALER_DATA_DIR is no longer used. Point HEALER_DATA_CONFIG at a "
            "data config file instead.",
            FutureWarning,
            stacklevel=2,
        )
    libraries["test"] = Library("test", "Test Set", str(_TEST_BB_PATH))
    return libraries


def _read_data_config(config_path: Path) -> Dict[str, Library]:
    if not config_path.is_file():
        raise FileNotFoundError(f"Data config not found: {config_path}")
    try:
        with open(config_path, "rb") as f:
            config = tomllib.load(f)
    except tomllib.TOMLDecodeError as e:
        raise ValueError(f"Cannot parse data config {config_path}: {e}") from e

    base_dir = config_path.resolve().parent
    libraries: Dict[str, Library] = {}
    for key, entry in config.items():
        if key == "test":
            raise ValueError(f'{config_path}: "test" is reserved for the bundled set')
        if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
            raise ValueError(f"{config_path}: library {key!r} needs a path")
        path = Path(entry["path"]).expanduser()
        libraries[key] = Library(
            key=key,
            label=entry.get("label", key),
            path=str(path if path.is_absolute() else base_dir / path),
        )
    return libraries


def resolve_bb_path(bb_source: str) -> str:
    """
    Resolve a building block source to an actual file path.

    Args:
        bb_source: A library key from the data config, "test", or a file path.
            Paths and config entries may contain glob patterns, in which case
            the most recently modified match is used.

    Returns:
        Resolved file path.

    Raises:
        FileNotFoundError: If no file matches.
    """
    libraries = load_libraries()
    pattern = libraries[bb_source].path if bb_source in libraries else bb_source
    p = Path(pattern)

    if any(ch in pattern for ch in ("*", "?", "[")):
        search_dir = p.parent if p.parent != Path() else Path.cwd()
        matches = list(search_dir.glob(p.name))
        if not matches:
            raise FileNotFoundError(f"No file matches {pattern!r}")
        matches.sort(key=lambda f: f.stat().st_mtime, reverse=True)
        return str(matches[0])

    if not p.exists():
        raise FileNotFoundError(f"Building block file not found: {p}")
    return str(p)


_RECORD_COUNT_CACHE: Dict[tuple, int] = {}
_COUNT_CHUNK_SIZE = 8 * 1024 * 1024


def count_records(sdf_path: str) -> int:
    """
    Count the molecule records in an SDF file by scanning for record delimiters.

    Args:
        sdf_path: Path to the SDF file.

    Returns:
        Number of records, or 0 if the file cannot be read.
    """
    path = Path(sdf_path)
    try:
        stat = path.stat()
    except OSError:
        logger.warning("Cannot stat building block file: %s", sdf_path)
        return 0

    key = (str(path.resolve()), stat.st_size, stat.st_mtime_ns)
    if key in _RECORD_COUNT_CACHE:
        return _RECORD_COUNT_CACHE[key]

    delimiter = b"\n$$$$"
    count = 0
    try:
        with open(path, "rb") as f:
            # Too short to hold a whole delimiter, so nothing is counted twice.
            overlap = len(delimiter) - 1
            tail = b""
            first = True
            while chunk := f.read(_COUNT_CHUNK_SIZE):
                if first:
                    if chunk.startswith(b"$$$$"):
                        count += 1
                    first = False
                buffer = tail + chunk
                count += buffer.count(delimiter)
                tail = buffer[-overlap:]
    except OSError as e:
        logger.warning("Cannot count records in %s: %s", sdf_path, e)
        return 0

    _RECORD_COUNT_CACHE[key] = count
    return count


@dataclass
class BBRepository:
    """
    Centralized repository for building blocks with lazy loading and caching.

    Attributes:
        source_path: Resolved path to the SDF file containing building blocks.

    Example:
        >>> repo = BBRepository.from_source("US_stock")
        >>> repo.load(reactions=my_reactions, show_progress=True)
        >>> bbs = repo.get_bbs_for_reactions(my_reactions)
    """

    source_path: str
    _supplier: SDMolSupplier = field(init=False, repr=False, default=None)
    _all_bbs: List[BuildingBlock] = field(default_factory=list, init=False, repr=False)
    _loaded: bool = field(default=False, init=False, repr=False)

    # Index mapping reaction names to sets of compatible BB indices
    _reaction_bb_indices: Dict[str, Set[int]] = field(
        default_factory=dict, init=False, repr=False
    )

    def __post_init__(self) -> None:
        self._supplier = SDMolSupplier(self.source_path, sanitize=True)

    @classmethod
    def from_source(cls, bb_source: str) -> "BBRepository":
        """
        Factory method to create a BBRepository from a source name or path.

        Args:
            bb_source: A library key from the data config, "test", or a file path.

        Returns:
            A new BBRepository instance.
        """
        resolved_path = resolve_bb_path(bb_source)
        return cls(source_path=resolved_path)

    @property
    def total_count(self) -> int:
        """Total number of BBs in source file (before filtering)."""
        return len(self._supplier)

    @property
    def loaded_count(self) -> int:
        """Number of BBs currently loaded in memory."""
        return len(self._all_bbs)

    @property
    def is_loaded(self) -> bool:
        """Whether BBs have been loaded from source."""
        return self._loaded

    def load(self, show_progress: Optional[bool] = None) -> "BBRepository":
        """
        Load ALL building blocks from the source file.

        All BBs are loaded regardless of reaction compatibility. The reaction
        index is built from the rxn_annotations property of each BB, allowing
        efficient filtering later via get_bbs_for_reactions().

        Args:
            show_progress: Whether to show a progress bar during loading. None
                shows one when stderr is a terminal.

        Returns:
            self (for method chaining).
        """
        if self._loaded:
            logger.debug("BBRepository already loaded, skipping reload")
            return self

        self._all_bbs = []
        self._reaction_bb_indices = {}

        fp_gen = get_fingerprint_generator()
        with progress_bar(
            self._supplier,
            desc="Loading building blocks",
            total=len(self._supplier),
            show_progress=show_progress,
            unit="bb",
        ) as supplier:
            for mol in supplier:
                if mol is None:
                    continue

                bb = BuildingBlock(mol)
                bb.fingerprint = fp_gen.GetFingerprint(bb.mol)
                bb_rxn_annotations = bb.get_parsed_prop("rxn_annotations")

                if not isinstance(bb_rxn_annotations, dict):
                    bb_rxn_annotations = {}

                # Store the BB
                bb_idx = len(self._all_bbs)
                self._all_bbs.append(bb)

                # Index by all reactions this BB is compatible with
                for rxn_name in bb_rxn_annotations.keys():
                    if rxn_name not in self._reaction_bb_indices:
                        self._reaction_bb_indices[rxn_name] = set()
                    self._reaction_bb_indices[rxn_name].add(bb_idx)

        self._loaded = True
        logger.info(
            "Loaded %d building blocks indexed for %d reaction types",
            len(self._all_bbs),
            len(self._reaction_bb_indices),
        )
        return self

    def get_bbs_for_reactions(
        self, reactions: List[ReactionTemplate21]
    ) -> List[BuildingBlock]:
        """
        Get BBs compatible with ANY of the given reactions.

        Args:
            reactions: List of reactions to filter by.

        Returns:
            List of BuildingBlock objects (references, not copies).
        """
        if not self._loaded:
            raise RuntimeError("BBRepository not loaded. Call load() first.")

        indices: Set[int] = set()
        for rxn in reactions:
            indices |= self._reaction_bb_indices.get(rxn.name, set())

        return [self._all_bbs[i] for i in sorted(indices)]

    def iter_bbs_for_reactions(
        self, reactions: List[ReactionTemplate21]
    ) -> Iterator[BuildingBlock]:
        """
        Memory-efficient iterator over reaction-compatible BBs.

        Args:
            reactions: List of reactions to filter by.

        Yields:
            BuildingBlock objects compatible with any of the given reactions.
        """
        if not self._loaded:
            raise RuntimeError("BBRepository not loaded. Call load() first.")

        indices: Set[int] = set()
        for rxn in reactions:
            indices |= self._reaction_bb_indices.get(rxn.name, set())

        for i in sorted(indices):
            yield self._all_bbs[i]

    def get_bb_by_index(self, idx: int) -> BuildingBlock:
        """
        Get a BB by its index in the loaded list.

        Args:
            idx: Index of the BB.

        Returns:
            The BuildingBlock at the given index.
        """
        if not self._loaded:
            raise RuntimeError("BBRepository not loaded. Call load() first.")
        return self._all_bbs[idx]

    def get_all_bbs(self) -> List[BuildingBlock]:
        """
        Get all loaded BBs.

        Returns:
            List of all loaded BuildingBlock objects.
        """
        if not self._loaded:
            raise RuntimeError("BBRepository not loaded. Call load() first.")
        return self._all_bbs

    def __iter__(self) -> Iterator[BuildingBlock]:
        """Iterate over all loaded BBs."""
        if not self._loaded:
            raise RuntimeError("BBRepository not loaded. Call load() first.")
        return iter(self._all_bbs)

    def __len__(self) -> int:
        """Number of loaded BBs."""
        return len(self._all_bbs)

    def __contains__(self, bb: BuildingBlock) -> bool:
        """Check if a BB is in the repository."""
        return bb in self._all_bbs

    def __getstate__(self) -> Dict[str, Any]:
        """Exclude unpicklable SDMolSupplier."""
        state = self.__dict__.copy()
        state["_supplier"] = None
        return state

    def __setstate__(self, state: Dict[str, Any]) -> None:
        """Restore SDMolSupplier on unpickle."""
        self.__dict__.update(state)
        self._supplier = SDMolSupplier(self.source_path, sanitize=True)


##### Module-Level Cache for Session-Wide Sharing #####

_REPOSITORY_CACHE: Dict[str, BBRepository] = {}


def get_repository(bb_source: str) -> BBRepository:
    """
    Get or create a BBRepository for the given source.

    This enables automatic sharing of BBRepository instances across
    multiple HEALER instances using the same BB source.

    Args:
        bb_source: A library key from the data config, "test", or a file path.

    Returns:
        A BBRepository instance (possibly cached).
    """
    resolved_path = resolve_bb_path(bb_source)

    if resolved_path not in _REPOSITORY_CACHE:
        _REPOSITORY_CACHE[resolved_path] = BBRepository(source_path=resolved_path)

    return _REPOSITORY_CACHE[resolved_path]


def clear_repository_cache() -> None:
    """
    Clear all cached repositories.

    Use this between batches or when switching to different BB sources
    to free memory.
    """
    _REPOSITORY_CACHE.clear()
