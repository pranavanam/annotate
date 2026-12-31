# Tests run locally only. There is deliberately no GitHub Actions workflow.
PY ?= .venv/bin/python

setup:
	python3 -m venv .venv && .venv/bin/pip install -e ".[dev]"

test:
	$(PY) -m pytest -q

.PHONY: setup test
