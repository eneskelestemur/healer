"""
FastAPI routes for HEALER web application.

Supports two modes:
- Local mode (default): Jobs run synchronously, no Redis/Celery needed
- Server mode: Jobs run via Celery workers with Redis backend

Set HEALER_SERVER_MODE=true to enable server mode.
"""

import io
import logging
import uuid
from pathlib import Path
from typing import Any, Dict, List, Optional

import pandas as pd
from fastapi import APIRouter, HTTPException
from fastapi.responses import StreamingResponse
from pydantic import BaseModel
from rdkit import Chem
from rdkit.Chem import QED, Descriptors, rdDepictor

from healer.utils import utils
from healer.web.interface import (
    SERVER_MODE,
    apply_server_limits,
    discover_building_blocks,
    get_server_limits,
    run_enumeration_job,
)
from healer.web.models import (
    JobResult,
    JobStatusResponse,
    JobSubmitResponse,
    MoleculeRequest,
    SiteRequest,
)

logger = logging.getLogger(__name__)

router = APIRouter(prefix="/api")

# ============================================================================
# Mode Detection
# ============================================================================

USE_CELERY = SERVER_MODE

# Try to import Celery components only if needed
celery_app = None
task_enumerate_molecule = None
task_enumerate_site = None
AsyncResult = None

if USE_CELERY:
    try:
        from celery.result import AsyncResult as _AsyncResult

        from healer.web.celery_worker import (
            celery_app as _celery_app,
        )
        from healer.web.celery_worker import (
            task_enumerate_molecule as _task_enumerate_molecule,
        )
        from healer.web.celery_worker import (
            task_enumerate_site as _task_enumerate_site,
        )

        celery_app = _celery_app
        task_enumerate_molecule = _task_enumerate_molecule
        task_enumerate_site = _task_enumerate_site
        AsyncResult = _AsyncResult
        logger.info("Running in SERVER mode (Celery/Redis)")
    except ImportError as e:
        logger.warning("Celery import failed (%s), falling back to local mode", e)
        USE_CELERY = False

if not USE_CELERY:
    logger.info("Running in LOCAL mode (synchronous)")

# ============================================================================
# In-Memory Job Store (for local mode)
# ============================================================================

_local_jobs: Dict[str, Dict[str, Any]] = {}


def _run_job_sync(job_id: str, job_type: str, params: dict) -> None:
    """Run a job synchronously and store results.

    No stages are reported: the request blocks until the job finishes, so the
    frontend only ever sees the final state. Local runs have a terminal for
    detail.
    """
    _local_jobs[job_id] = {"status": "STARTED", "result": None, "error": None}

    try:
        _local_jobs[job_id] = {
            "status": "SUCCESS",
            "result": run_enumeration_job(job_type, params),
            "error": None,
        }
    except Exception as e:
        _local_jobs[job_id] = {
            "status": "FAILURE",
            "result": None,
            "error": str(e),
        }


# ============================================================================
# Enumeration Endpoints
# ============================================================================


def _limited(params: dict, job_type: str) -> dict:
    try:
        return apply_server_limits(params, job_type)
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e)) from e


@router.post("/enumerate/molecule", response_model=JobSubmitResponse)
async def submit_molecule_enumeration(request: MoleculeRequest):
    params = request.model_dump() if hasattr(request, "model_dump") else request.dict()
    params = _limited(params, "molecule")

    if USE_CELERY:
        task = task_enumerate_molecule.delay(params)
        return JobSubmitResponse(job_id=task.id, status="submitted")
    else:
        # Local synchronous mode
        job_id = str(uuid.uuid4())
        _run_job_sync(job_id, "molecule", params)
        return JobSubmitResponse(job_id=job_id, status="submitted")


@router.post("/enumerate/site", response_model=JobSubmitResponse)
async def submit_site_enumeration(request: SiteRequest):
    params = request.model_dump() if hasattr(request, "model_dump") else request.dict()
    params = _limited(params, "site")

    if USE_CELERY:
        task = task_enumerate_site.delay(params)
        return JobSubmitResponse(job_id=task.id, status="submitted")
    else:
        # Local synchronous mode
        job_id = str(uuid.uuid4())
        _run_job_sync(job_id, "site", params)
        return JobSubmitResponse(job_id=job_id, status="submitted")


@router.get("/jobs/{job_id}", response_model=JobStatusResponse)
async def get_job_status(job_id: str):
    if USE_CELERY:
        task_result = AsyncResult(job_id, app=celery_app)
        response = JobStatusResponse(job_id=job_id, status=task_result.status)

        if task_result.status == "SUCCESS":
            response.result = JobResult(**task_result.result)
        elif task_result.status == "FAILURE":
            response.error = str(task_result.result)
        elif task_result.status == "PROGRESS" and isinstance(task_result.info, dict):
            response.progress = task_result.info

        return response
    else:
        # Local mode
        if job_id not in _local_jobs:
            raise HTTPException(status_code=404, detail="Job not found")

        job = _local_jobs[job_id]
        response = JobStatusResponse(job_id=job_id, status=job["status"])

        if job["status"] == "SUCCESS":
            response.result = JobResult(**job["result"])
        elif job["status"] == "FAILURE":
            response.error = job["error"]

        return response


@router.post("/jobs/{job_id}/cancel")
async def cancel_job(job_id: str):
    """Cancel a running or pending job."""
    if USE_CELERY:
        try:
            # Revoke the task - terminate=True kills running tasks
            celery_app.control.revoke(job_id, terminate=True)
            return {"job_id": job_id, "status": "cancelled"}
        except Exception as e:
            logger.error("Failed to cancel job %s: %s", job_id, e)
            raise HTTPException(status_code=500, detail="Failed to cancel job") from e
    else:
        # Local mode - can't really cancel synchronous jobs
        # But we can mark it as cancelled if it exists
        if job_id in _local_jobs:
            _local_jobs[job_id]["status"] = "CANCELLED"
            return {
                "job_id": job_id,
                "status": "cancelled",
                "note": "Local mode - job may have already completed",
            }
        raise HTTPException(status_code=400, detail="Cannot cancel jobs in local mode")


@router.get("/info/mode")
async def get_server_mode():
    """Return the current server mode (for UI to know if cancel is available)."""
    return {"mode": "celery" if USE_CELERY else "local"}


@router.get("/info/limits")
async def get_server_limits_endpoint():
    """Return the server parameter limits for UI validation."""
    return {"server_mode": SERVER_MODE, "limits": get_server_limits()}


@router.get("/info/building-blocks")
def get_available_building_blocks():
    """Return list of available building block libraries."""
    return {"building_blocks": discover_building_blocks()}


@router.get("/jobs/{job_id}/download")
async def download_job_results(job_id: str):
    if USE_CELERY:
        task_result = AsyncResult(job_id, app=celery_app)
        if task_result.status != "SUCCESS":
            raise HTTPException(status_code=400, detail="Job not completed or failed")
        results = task_result.result.get("complete", [])
    else:
        if job_id not in _local_jobs:
            raise HTTPException(status_code=404, detail="Job not found")
        job = _local_jobs[job_id]
        if job["status"] != "SUCCESS":
            raise HTTPException(status_code=400, detail="Job not completed or failed")
        results = job["result"].get("complete", [])

    if not results:
        raise HTTPException(status_code=404, detail="No results found")

    df = pd.DataFrame(results)
    stream = io.StringIO()
    df.to_csv(stream, index=False)

    response = StreamingResponse(iter([stream.getvalue()]), media_type="text/csv")
    response.headers["Content-Disposition"] = (
        f"attachment; filename=healer_results_{job_id}.csv"
    )
    return response


# ============================================================================
# Utility Endpoints
# ============================================================================


class SmilesRequest(BaseModel):
    smiles: str


class RenderRequest(BaseModel):
    smiles: str
    bbs: Optional[List[str]] = None
    alpha: float = 0.4
    bgColor: str = "rgba(255, 255, 255, 1.0)"


@router.get("/utils/reaction-tags")
async def get_reaction_tags():
    """Return a list of available reaction tags."""
    try:
        # Reaction tags always come from package data
        healer_pkg = Path(__file__).parent.parent
        reaction_tags_path = healer_pkg / "data" / "reactions" / "reaction_tags.txt"

        if not reaction_tags_path.exists():
            logger.warning("reaction_tags.txt not found, returning default tags")
            return [
                "amide coupling",
                "amide",
                "C-N bond formation",
                "C-N",
                "alkylation",
                "N-arylation",
                "azole",
                "amination",
            ]

        with open(reaction_tags_path, "r") as f:
            tags = [line.strip() for line in f if line.strip()]

        if SERVER_MODE and get_server_limits()["max_reaction_tags"] >= 0:
            tags = [tag for tag in tags if tag.lower() != "all"]

        return tags

    except Exception as e:
        logger.error("Error loading reaction tags: %s", e)
        return []


@router.post("/utils/smiles-to-mol")
async def smiles_to_molfile(request: SmilesRequest):
    try:
        smiles = request.smiles.strip()
        if not smiles:
            raise HTTPException(status_code=400, detail="No SMILES provided")

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise HTTPException(status_code=400, detail="Invalid SMILES format")

        rdDepictor.Compute2DCoords(mol)
        molblock = Chem.MolToMolBlock(mol)

        return {"molblock": molblock}

    except HTTPException:
        raise
    except Exception as e:
        logger.error("Error converting SMILES: %s", e)
        raise HTTPException(status_code=500, detail="Error processing molecule") from e


@router.post("/utils/render-mol-with-indices")
async def render_mol_with_indices(request: SmilesRequest):
    """Return a base64 SVG of the molecule with atom indices labeled, plus properties."""
    try:
        smiles = request.smiles.strip()
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise HTTPException(status_code=400, detail="Invalid SMILES")

        props = {
            "MW": round(Descriptors.MolWt(mol), 2),
            "LogP": round(Descriptors.MolLogP(mol), 2),
            "HBA": Descriptors.NumHAcceptors(mol),
            "HBD": Descriptors.NumHDonors(mol),
            "TPSA": round(Descriptors.TPSA(mol), 2),
            "QED": round(QED.qed(mol), 3),
        }

        svg_data_uri = utils.get_svg_mol(
            mol, legend="", show_idx=True, width=250, height=125
        )
        return {"svg": svg_data_uri, "properties": props}
    except HTTPException:
        raise
    except Exception as e:
        logger.error("Error rendering molecule: %s", e)
        raise HTTPException(status_code=500, detail="Error rendering molecule") from e


@router.post("/utils/render-result")
async def render_result(request: RenderRequest):
    """Return a base64 SVG of the result molecule, highlighting BBs if provided."""
    try:
        smiles = request.smiles.strip()
        alpha = float(request.alpha)
        # get tuple from bgColor: 'rgba(235, 64, 52, 0.06)' -> (235, 64, 52)
        bg_color = (
            request.bgColor.replace(" ", "")
            .replace("rgba(", "")
            .replace(")", "")
            .split(",")
        )
        bg_color = tuple(
            int(c) / 255.0 for c in bg_color[:3]
        )  # ignore alpha for bg color
        if request.bbs:
            valid_bbs = [bb for bb in request.bbs if bb and bb.strip()]
            if valid_bbs:
                try:
                    svg_data_uri = utils.get_svg_mol_with_bbs(
                        smiles,
                        valid_bbs,
                        legend="",
                        alpha=alpha,
                        bg_color_for_transparency=bg_color,
                    )
                    return {"svg": svg_data_uri}
                except Exception as e:
                    logger.warning("Error highlighting BBs: %s", e)

        svg_data_uri = utils.get_svg_mol(smiles, legend="")
        return {"svg": svg_data_uri}
    except Exception as e:
        try:
            svg_data_uri = utils.get_svg_mol(request.smiles, legend="")
            return {"svg": svg_data_uri}
        except Exception as fallback_error:
            logger.error(
                "Error rendering result: %s (fallback render also failed: %s)",
                e,
                fallback_error,
            )
            raise HTTPException(status_code=500, detail="Error rendering result") from e
