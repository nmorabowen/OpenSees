"""WP-237d: pytest plugin of the ``limit-open-solver`` lane. A run with a skipped test fails (ADR 237, 16.2).

The markers of ``tests/conftest.py`` skip a test without a word in the test file: ``slow`` without ``--runslow``, ``zone_b``
without gmsh, both zones together. So no search of the lane's sources can show that nothing skips; the run itself has to
say it. Every lane test file names this module in ``pytest_plugins``, so pytest loads it with the first of them,
whatever the command line is. An expected failure counts as a skip: its test does not guard anything either.
"""
import pytest

NOT_RUN = ("skipped", "xfailed", "xpassed")


def not_run(config):
    """The reports of this run, collection included, that are neither a pass nor a failure."""
    reporter = config.pluginmanager.get_plugin("terminalreporter")
    return [report for outcome in NOT_RUN for report in reporter.stats.get(outcome, [])]


def pytest_sessionfinish(session):
    if session.exitstatus == pytest.ExitCode.OK and not_run(session.config):
        session.exitstatus = pytest.ExitCode.TESTS_FAILED


def pytest_terminal_summary(terminalreporter, config):
    reports = not_run(config)
    if reports:
        terminalreporter.section("the limit lane may not skip: this run FAILS")
        for report in reports:
            reason = report.longrepr[2] if isinstance(report.longrepr, tuple) else getattr(report, "wasxfail", "")
            terminalreporter.line(f"{report.nodeid}: {reason}")
