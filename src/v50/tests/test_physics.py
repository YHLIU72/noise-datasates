from ..audit.verify import run_verification


def test_verification_suite_passes():
    result = run_verification(None)
    failed = [c["name"] for c in result["checks"] if not c["passed"]]
    assert result["all_passed"], failed
