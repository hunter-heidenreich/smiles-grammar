"""Pytest configuration, Hypothesis profiles, and shared optional-toolkit fixtures."""

import os

import pytest
from hypothesis import settings

settings.register_profile("fast", max_examples=40, stateful_step_count=12, deadline=None)
settings.register_profile("default", max_examples=120, stateful_step_count=20, deadline=None)
settings.register_profile("deep", max_examples=1500, stateful_step_count=35, deadline=None)
settings.load_profile(os.getenv("HYPOTHESIS_PROFILE", "default"))


@pytest.fixture(scope="session")
def rdkit_chem():
    """Return ``rdkit.Chem`` with noisy RDKit logs silenced, skipping if unavailable."""
    chem = pytest.importorskip("rdkit.Chem")
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    return chem
