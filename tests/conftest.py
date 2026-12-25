import pytest

from rd_overpartitions.reproduce import CheckResult, run_all


@pytest.fixture(scope="session")
def reproduction() -> list[CheckResult]:
    """The full reproduction, run once per test session."""
    return run_all()
