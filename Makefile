.DEFAULT_GOAL := help
SHELL := /bin/bash

VENV := .venv
PY := $(VENV)/bin/python
UV := $(shell command -v uv 2>/dev/null || echo "$$HOME/.local/bin/uv")

.PHONY: help
help: ## Show this help
	@grep -hE '^[a-zA-Z_-]+:.*?## ' $(MAKEFILE_LIST) | \
		awk 'BEGIN {FS = ":.*?## "}; {printf "  \033[36m%-16s\033[0m %s\n", $$1, $$2}'

$(VENV): pyproject.toml
	@if command -v uv >/dev/null 2>&1 || [ -x "$(UV)" ]; then \
		"$(UV)" venv --python 3.12 $(VENV) && "$(UV)" pip install --python $(PY) -e ".[dev]"; \
	else \
		echo "uv not found; falling back to venv + pip"; \
		python3 -m venv $(VENV) && $(PY) -m pip install -U pip && $(PY) -m pip install -e ".[dev]"; \
	fi
	@touch $(VENV)

.PHONY: install
install: $(VENV) ## Create the virtualenv and install the package
	@echo "Installed. Try: make data && make demo"

.PHONY: data
data: $(VENV) ## Download the five genomes from NCBI (~18 MB, one time)
	$(VENV)/bin/cyanoscope fetch

.PHONY: fixtures
fixtures: $(VENV) ## Rebuild the committed marker gene fixtures from the genomes
	$(PY) scripts/build_fixtures.py --force

.PHONY: demo
demo: $(VENV) ## Run the analyses shown in the README
	$(VENV)/bin/cyanoscope demo

.PHONY: dev
dev: $(VENV) ## Run the API with auto-reload on http://localhost:8000
	$(VENV)/bin/cyanoscope serve --reload --host 0.0.0.0

.PHONY: web
web: ## Run the frontend dev server
	cd web && npm install && npm run dev

.PHONY: test
test: $(VENV) ## Run the test suite
	$(PY) -m pytest -m "not slow and not genomes"

.PHONY: test-all
test-all: $(VENV) ## Run every test, including slow and genome-dependent ones
	$(PY) -m pytest

.PHONY: cov
cov: $(VENV) ## Run tests with a coverage report
	$(PY) -m pytest --cov=cyanoscope --cov-report=term-missing --cov-report=html

.PHONY: lint
lint: $(VENV) ## Check formatting, lint rules and types
	$(VENV)/bin/ruff format --check src tests scripts
	$(VENV)/bin/ruff check src tests scripts
	$(VENV)/bin/mypy

.PHONY: format
format: $(VENV) ## Auto-fix formatting and lint issues
	$(VENV)/bin/ruff format src tests scripts
	$(VENV)/bin/ruff check --fix src tests scripts

.PHONY: docker
docker: ## Build the container image
	docker build -t cyanoscope:local .

.PHONY: docker-run
docker-run: docker ## Build and run the container on port 8000
	docker run --rm -p 8000:8000 cyanoscope:local

.PHONY: clean
clean: ## Remove build artefacts and caches
	rm -rf .venv .pytest_cache .ruff_cache .mypy_cache htmlcov .coverage dist build
	find . -type d -name __pycache__ -prune -exec rm -rf {} +

.PHONY: clean-data
clean-data: ## Delete downloaded genomes (fixtures are kept)
	rm -f data/genomes/*.fasta
