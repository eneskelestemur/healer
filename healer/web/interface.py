"""
Interface utilities for HEALER classes to standardize web app interactions.
Adapted for the internal web package.
"""

import logging
import os
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple, Union

from rdkit import Chem

from healer.application.healer import FragmentHEALER, MoleculeHEALER, SiteHEALER
from healer.domain.bb_repository import count_records
from healer.domain.bb_repository import resolve_bb_path as _repo_resolve_bb_path

logger = logging.getLogger(__name__)

# Reactions always come from package data
HEALER_PKG = Path(__file__).parent.parent
REACTIONS_PATH = HEALER_PKG / "data" / "reactions" / "reactions.json"

# Building blocks can be overridden via HEALER_DATA_DIR
_env_data_dir = os.environ.get("HEALER_DATA_DIR")
if _env_data_dir:
    BB_BASE_PATH = Path(_env_data_dir)
else:
    BB_BASE_PATH = HEALER_PKG / "data" / "buildingblocks"

# Named short-keys usable in both CLI and the web dropdown.
# Keys match bb_repository.py; subdirectory names are the actual dir names on disk.
_BB_NAMED_SOURCES: Dict[str, Dict[str, str]] = {
    "US_stock": {
        "subdir": "Enamine_Rush-Delivery_Building_Blocks-US",
        "label": "Enamine US Stock",
    },
    "EU_stock": {
        "subdir": "Enamine_Rush-Delivery_Building_Blocks-EU",
        "label": "Enamine EU Stock",
    },
    "Global_stock": {
        "subdir": "Enamine_Building_Blocks_Stock",
        "label": "Enamine Global Stock",
    },
    "Molport_Fast_Delivery": {
        "subdir": "Molport_Full_BB_PRO_US_EU_UK_0726_Fast_Delivery",
        "label": "Molport Fast Delivery",
    },
    "test": {"subdir": None, "label": "Test Set"},
}

# Fallback pretty-name lookup for any extra SDF files found by rglob
# (keyed on the stem without "_processed")
_EXTRA_PRETTY_NAMES: Dict[str, str] = {}

# Stage keys reported while a job runs, in the order they occur.
STAGES = ("loading", "fragmenting", "enumerating", "profiling")

SERVER_MODE = os.environ.get("HEALER_SERVER_MODE", "false").lower() == "true"

# Default limits for server mode (can be overridden via env vars)
SERVER_LIMITS = {
    "max_evals_per_comp": int(os.environ.get("HEALER_LIMIT_MAX_EVALS", 1000000)),
    "max_products_per_comp": int(os.environ.get("HEALER_LIMIT_MAX_PRODUCTS", 1000)),
    "max_total_products": int(os.environ.get("HEALER_LIMIT_MAX_TOTAL", 50000)),
    "sim_threshold_min": float(os.environ.get("HEALER_LIMIT_SIM_MIN", 0.65)),
    "sim_threshold_max": float(os.environ.get("HEALER_LIMIT_SIM_MAX", 1.0)),
    "max_bbs_per_frag": int(os.environ.get("HEALER_LIMIT_MAX_BBS", 10)),
    "n_compositions_max": int(os.environ.get("HEALER_LIMIT_N_COMP", 50)),
    "retro_depth_max": int(os.environ.get("HEALER_LIMIT_RETRO_DEPTH", 2)),
    "min_frag_size_min": int(os.environ.get("HEALER_LIMIT_MIN_FRAG", 7)),
    "max_reaction_tags": int(os.environ.get("HEALER_LIMIT_MAX_RXN_TAGS", 10)),
}


def get_server_limits() -> Dict[str, Any]:
    """Return server limits configuration."""
    return SERVER_LIMITS.copy()


def apply_server_limits(
    params: Dict[str, Any], healer_type: str = "molecule"
) -> Dict[str, Any]:
    """
    Apply server limits to request parameters if in server mode.

    A limit of -1 disables that limit. Numeric parameters are clamped into
    range; reaction tags that exceed the limit are rejected.

    Raises:
        ValueError: if the reaction tags exceed the limit, or include "all"
            while the tag limit is in effect.
    """
    if not SERVER_MODE:
        return params

    limited = params.copy()

    # The engine treats None and 0 as no limit, so both are capped too.
    for key in ("max_evals_per_comp", "max_products_per_comp", "max_total_products"):
        cap = SERVER_LIMITS[key]
        if key not in limited or cap < 0:
            continue
        value = limited[key]
        if value is None or value <= 0 or value > cap:
            limited[key] = cap

    max_tags = SERVER_LIMITS["max_reaction_tags"]
    tags = limited.get("reaction_tags") or []
    if max_tags >= 0:
        if any(tag.lower() == "all" for tag in tags):
            raise ValueError('The "all" reaction tag is not available on this server')
        if len(tags) > max_tags:
            raise ValueError(f"At most {max_tags} reaction tags can be selected")

    if healer_type in ("molecule", "fragment"):
        if "sim_threshold" in limited:
            limited["sim_threshold"] = max(
                SERVER_LIMITS["sim_threshold_min"],
                min(limited["sim_threshold"], SERVER_LIMITS["sim_threshold_max"]),
            )

        upper_caps = {
            "max_bbs_per_frag": "max_bbs_per_frag",
            "n_compositions": "n_compositions_max",
            "retro_tree_depth": "retro_depth_max",
        }
        for key, limit_key in upper_caps.items():
            cap = SERVER_LIMITS[limit_key]
            if key in limited and cap >= 0 and limited[key] > cap:
                limited[key] = cap

        min_size = SERVER_LIMITS["min_frag_size_min"]
        if "min_frag_size" in limited and min_size >= 0:
            limited["min_frag_size"] = max(limited["min_frag_size"], min_size)

    return limited


def discover_building_blocks() -> List[Dict[str, Any]]:
    """
    Discover available processed building block files under BB_BASE_PATH.

    Returns:
        List of dicts with:
          'value' — absolute path to the SDF file (passed as bb_source to enumeration)
          'label' — human-readable display name
          'count' — number of building blocks in the file
          'key'   — short named key (e.g. "US_stock"), present only for known sources
    """
    if not BB_BASE_PATH.exists():
        logger.warning(f"Building blocks directory not found: {BB_BASE_PATH}")
        return []

    seen_paths: set = set()
    options: List[Dict[str, Any]] = []

    # 1. Walk named sources first so they appear at the top with their pretty labels
    for key, info in _BB_NAMED_SOURCES.items():
        subdir = info["subdir"]
        if subdir is None:
            # e.g. "test" — look for *_processed.sdf directly in BB_BASE_PATH
            matches = sorted(BB_BASE_PATH.glob("*_processed.sdf"))
        else:
            target_dir = BB_BASE_PATH / subdir
            if not target_dir.exists():
                continue
            matches = sorted(target_dir.glob("*_processed.sdf"))

        for sdf_path in matches:
            abs_path = str(sdf_path.resolve())
            if abs_path in seen_paths:
                continue
            seen_paths.add(abs_path)
            options.append(
                {
                    "value": abs_path,
                    "label": info["label"],
                    "count": count_records(abs_path),
                    "key": key,
                }
            )

    # 2. Catch any remaining *_processed.sdf files not covered by named sources
    for sdf_path in sorted(BB_BASE_PATH.rglob("*_processed.sdf")):
        abs_path = str(sdf_path.resolve())
        if abs_path in seen_paths:
            continue
        seen_paths.add(abs_path)
        stem = sdf_path.stem.replace("_processed", "")
        label = _EXTRA_PRETTY_NAMES.get(stem, stem.replace("_", " "))
        options.append(
            {"value": abs_path, "label": label, "count": count_records(abs_path)}
        )

    return options


def resolve_bb_path(bb_source: str) -> str:
    """
    Resolve a bb_source to an absolute SDF file path.

    Accepts:
      - A named short-key ("US_stock", "EU_stock", "Global_stock",
        "Molport_Fast_Delivery", "test")
      - An absolute path (returned as-is after existence check)
      - A path relative to BB_BASE_PATH
    """
    return _repo_resolve_bb_path(bb_source, base_dir=BB_BASE_PATH)


def count_molecular_fragments(smiles: str) -> int:
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return 0
        fragments = Chem.GetMolFrags(mol, asMols=True)
        return len(fragments)
    except Exception as e:
        logger.error(f"Error counting fragments in {smiles}: {e}")
        return 0


def create_molecule_healer(
    bb_source: str = "test",
    reaction_tags: List[str] = None,
    sim_threshold: float = 0.15,
    max_bbs_per_frag: int = -1,
    verbose: int = 1,
    shuffle_bb_order: bool = False,
    use_fragment_healer: bool = False,
) -> Union[MoleculeHEALER, FragmentHEALER]:

    if reaction_tags is None:
        reaction_tags = [
            "amide coupling",
            "amide",
            "C-N bond formation",
            "C-N",
            "alkylation",
            "N-arylation",
            "azole",
            "amination",
        ]

    bb_path = resolve_bb_path(bb_source)

    common_kwargs = {
        "bb_source": bb_path,
        "reaction_tags": reaction_tags,
        "shuffle_bb_order": shuffle_bb_order,
        "sim_threshold": sim_threshold,
        "max_bbs_per_frag": max_bbs_per_frag,
        "verbose": verbose,
    }

    if use_fragment_healer:
        return FragmentHEALER(**common_kwargs)
    else:
        return MoleculeHEALER(**common_kwargs)


def create_site_healer(
    bb_source: str = "test",
    reaction_tags: List[str] = None,
    rules: Dict[str, Tuple[int, int]] = None,
    struct_rules: List[str] = None,
    verbose: int = 1,
    shuffle_bb_order: bool = False,
) -> SiteHEALER:

    if reaction_tags is None:
        reaction_tags = [
            "amide coupling",
            "amide",
            "C-N bond formation",
            "C-N",
            "alkylation",
            "N-arylation",
            "azole",
            "amination",
        ]

    if rules is None:
        rules = {
            "MW": (0, 100),
            "HBD": (0, 5),
            "HBA": (0, 5),
            "TPSA": (0, 100),
            "RotB": (0, 10),
            "Rings": (0, 10),
            "ArRings": (0, 5),
            "Chiral": (0, 5),
        }

    if struct_rules is None:
        struct_rules = []

    bb_path = resolve_bb_path(bb_source)

    return SiteHEALER(
        bb_source=bb_path,
        reaction_tags=reaction_tags,
        rules=rules,
        struct_rules=struct_rules,
        shuffle_bb_order=shuffle_bb_order,
        verbose=verbose,
    )


def run_molecule_enumeration(
    molecule: str,
    bb_source: str,
    reaction_tags: List[str],
    custom_sites: Optional[List[Tuple[int, int]]] = None,
    sim_threshold: float = 0.15,
    n_compositions: int = 10,
    randomize_compositions: bool = False,
    random_seed: int = -1,
    retro_tree_depth: int = 1,
    min_frag_size: int = 3,
    max_bbs_per_frag: int = -1,
    shuffle_bb_order: bool = False,
    max_evals_per_comp: Optional[int] = None,
    max_products_per_comp: Optional[int] = None,
    max_total_products: Optional[int] = None,
    use_fragment_healer: bool = False,
    on_stage: Optional[Callable[[str], None]] = None,
) -> List[Dict[str, Any]]:

    notify = on_stage if on_stage is not None else lambda stage: None

    try:
        num_fragments = count_molecular_fragments(molecule)
        auto_use_fragment_healer = num_fragments > 1
        final_use_fragment_healer = use_fragment_healer or auto_use_fragment_healer

        notify("loading")
        healer = create_molecule_healer(
            bb_source=bb_source,
            reaction_tags=reaction_tags,
            sim_threshold=sim_threshold,
            max_bbs_per_frag=max_bbs_per_frag,
            verbose=1,
            shuffle_bb_order=shuffle_bb_order,
            use_fragment_healer=final_use_fragment_healer,
        )

        notify("fragmenting")
        if final_use_fragment_healer:
            healer.set_query_mol(query_mol=molecule)
        else:
            healer.set_query_mol(
                query_mol=molecule,
                n_compositions=n_compositions,
                randomize_compositions=randomize_compositions,
                random_seed=random_seed,
                custom_split_sites=[custom_sites] if custom_sites else None,
                retro_tree_depth=retro_tree_depth,
                min_frag_size=min_frag_size,
            )

        notify("enumerating")
        healer.enumerate(
            max_evals_per_comp=max_evals_per_comp,
            max_products_per_comp=max_products_per_comp,
            max_total_products=max_total_products,
        )
        notify("profiling")
        return healer.get_results(
            as_dict=True, calc_similarity=True, calc_properties=True
        )

    except Exception as e:
        logger.error(f"Error in molecule enumeration: {str(e)}")
        raise


def run_site_enumeration(
    molecule: str,
    bb_source: str,
    reaction_tags: List[str],
    reactive_sites: Optional[List[int]] = None,
    rules: Dict[str, Tuple[int, int]] = None,
    struct_rules: List[str] = None,
    shuffle_bb_order: bool = False,
    max_evals_per_comp: Optional[int] = None,
    max_products_per_comp: Optional[int] = None,
    max_total_products: Optional[int] = None,
    on_stage: Optional[Callable[[str], None]] = None,
) -> List[Dict[str, Any]]:

    notify = on_stage if on_stage is not None else lambda stage: None

    try:
        notify("loading")
        healer = create_site_healer(
            bb_source=bb_source,
            reaction_tags=reaction_tags,
            rules=rules,
            struct_rules=struct_rules,
            shuffle_bb_order=shuffle_bb_order,
            verbose=1,
        )

        notify("fragmenting")
        healer.set_query_mol(query_mol=molecule, reactive_sites=reactive_sites)

        notify("enumerating")
        healer.enumerate(
            max_evals_per_comp=max_evals_per_comp,
            max_products_per_comp=max_products_per_comp,
            max_total_products=max_total_products,
        )
        notify("profiling")
        return healer.get_results(
            as_dict=True, calc_similarity=True, calc_properties=True
        )

    except Exception as e:
        logger.error(f"Error in site enumeration: {str(e)}")
        raise


def format_enumeration_results(
    results: List[Dict[str, Any]], app_type: str
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    display_results = []
    complete_results = []

    for result in results:
        complete_result = result.copy()
        complete_results.append(complete_result)

        display_result = {
            "Product": result.get("Product", ""),
            "Similarity_to_query": result.get("Similarity_to_query", 0.0),
            "QED": result.get("qed", 0.0),
        }

        if "stoplight_color" in result:
            display_result["stoplight_color"] = result["stoplight_color"]

        bb_keys = [
            k for k in result.keys() if k.startswith("BB") and not k.startswith("BBID")
        ]
        bb_keys.sort(key=lambda x: int(x[2:]))

        if app_type == "molecule":
            for i, bb_key in enumerate(bb_keys, 1):
                if result.get(bb_key):
                    display_result[f"BB{i}"] = result[bb_key]
                    for prefix in ("BBID", "URL"):
                        if result.get(f"{prefix}{i}"):
                            display_result[f"{prefix}{i}"] = result[f"{prefix}{i}"]
        elif app_type == "site":
            if bb_keys and result.get(bb_keys[1]):
                display_result["BB"] = result[bb_keys[1]]
                for prefix in ("BBID", "URL"):
                    if result.get(f"{prefix}2"):
                        display_result[prefix] = result[f"{prefix}2"]

        rxn_keys = [
            k for k in result.keys() if k.startswith("Reaction") and k.endswith("_name")
        ]
        if rxn_keys:
            rxn_keys.sort(key=lambda x: int(x.split("_")[0][8:]))
            reaction_names = [result.get(k, "") for k in rxn_keys if result.get(k)]
            if reaction_names:
                display_result["Reaction_name"] = " -> ".join(reaction_names)

        display_results.append(display_result)

    return display_results, complete_results


def run_enumeration_job(
    job_type: str,
    params: Dict[str, Any],
    on_stage: Optional[Callable[[str], None]] = None,
) -> Dict[str, Any]:
    """
    Run one enumeration job and build the payload served to the frontend.

    Args:
        job_type: "molecule" or "site".
        params: request fields for the matching enumeration function.
        on_stage: called with each stage key from STAGES as it begins.

    Returns:
        Dict with 'display' rows, 'complete' rows, and 'stats'.
    """
    stage_times: Dict[str, float] = {}

    def track(stage: str) -> None:
        stage_times[stage] = time.perf_counter()
        if on_stage is not None:
            on_stage(stage)

    if job_type == "molecule":
        raw_results = run_molecule_enumeration(**params, on_stage=track)
    else:
        raw_results = run_site_enumeration(**params, on_stage=track)

    display_res, complete_res = format_enumeration_results(raw_results, job_type)

    # Timed from the first stage after the library load, which happens once per
    # worker and would otherwise dominate the figure shown to the user.
    clock = stage_times.get("fragmenting")
    stats = {
        "n_molecules": max(len(display_res) - 1, 0),  # row one is the query
        "seconds": round(time.perf_counter() - clock, 1) if clock else None,
    }
    return {"display": display_res, "complete": complete_res, "stats": stats}
