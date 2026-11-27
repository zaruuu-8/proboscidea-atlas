# Proboscidea Atlas — reproducible entry points. Run `make help`.
.PHONY: help setup tools fetch fetch-offline analyze verify test test-py test-ui lint dev build report figures all clean-run

help:            ## list targets
	@grep -E '^[a-z-]+:.*##' $(MAKEFILE_LIST) | sed 's/:.*##/\t/'

setup: tools     ## install Python env (uv), IQ-TREE, and frontend packages
	uv sync --frozen
	cd app && npm ci

tools:           ## check MAFFT, install pinned IQ-TREE into ./tools
	@command -v mafft >/dev/null || { echo "MAFFT missing: brew install mafft (macOS) / sudo apt-get install mafft (Linux)"; exit 1; }
	./scripts/install_iqtree.sh

fetch:           ## download any missing GenBank records from NCBI (network)
	uv run python scripts/fetch.py

fetch-offline:   ## verify the cached snapshot only (no network)
	uv run python scripts/fetch.py --offline

analyze:         ## run the full analysis from the cache and publish the bundle to app/public/data
	uv run python scripts/analyze.py

verify:          ## re-run the pipeline and check byte-identical outputs
	uv run python scripts/verify_determinism.py

figures:         ## render report figures from the latest run
	uv run python scripts/make_figures.py

report: figures  ## regenerate reports/REPORT.md numbers from the latest run
	uv run python scripts/build_report.py

test: test-py test-ui  ## all tests

test-py:         ## Python unit + integration tests
	uv run pytest -q

test-ui:         ## frontend tests
	cd app && npm test -- --run

lint:
	uv run ruff check src tests scripts
	cd app && npm run lint

dev:             ## start the atlas at http://localhost:5173
	cd app && npm run dev

build:           ## production build of the static atlas into app/dist
	cd app && npm run build

all: fetch-offline analyze test build  ## offline end-to-end from the committed snapshot
