# Entry points of the analysis. See README.md for the software needed and tools/run_pipeline.py for options.
#
#   make all         every step on the study data (needs the private registry and input configuration)
#   make synthetic   every step on synthetic data, in $(SYNTHETIC_DIR)/ (no private file is read)
#   make figures     redraw the figures, legends and table values from the aggregate release only
#   make displays    the same, with the review PDF of all tables and figures
#   make check       public tests and the leak scan of the committed files (of the folder when not a git clone)
#   make verify      study team only: golden checks of a run on the clinical data against release 2.13
#   make list        list the steps
#
# Long runs can be resumed: run the same target again. Single steps: python tools/run_pipeline.py run --steps 09d

PYTHON ?= python
SYNTHETIC_DIR ?= synthetic_run
AGGREGATES ?= aggregates
DISPLAYS ?= results/displays
LEAK_DENY_LIST ?=
export PYTHONPATH := $(CURDIR)/src

.PHONY: all synthetic figures displays check test leak-scan verify list

all:
	$(PYTHON) tools/run_pipeline.py run

synthetic:
	$(PYTHON) tools/run_pipeline.py synthetic --work $(SYNTHETIC_DIR)

figures:
	$(PYTHON) tools/run_pipeline.py figures --aggregates $(AGGREGATES) --out $(DISPLAYS)

displays:
	$(PYTHON) tools/run_pipeline.py displays --aggregates $(AGGREGATES) --out $(DISPLAYS)

check: test leak-scan

test:
	KCNH2_REGISTRY= KCNH2_INPUTS= KCNH2_SYNTHETIC=1 $(PYTHON) -m pytest -q -p no:cacheprovider tests

leak-scan:
	@rm -rf .leak_scan && mkdir .leak_scan && \
	if git rev-parse --is-inside-work-tree >/dev/null 2>&1; then git archive HEAD | tar -x -C .leak_scan; \
	else tar -cf - --exclude=./.leak_scan --exclude=./.venv --exclude=./$(SYNTHETIC_DIR) --exclude=./results --exclude=./data \
	    --exclude=./logs --exclude=__pycache__ . | tar -x -C .leak_scan; fi
	@$(PYTHON) tools/leak_scan.py .leak_scan --allow-list tools/leak_allow.txt --summary-only \
	    $(if $(LEAK_DENY_LIST),--deny-list $(LEAK_DENY_LIST)); status=$$?; rm -rf .leak_scan; exit $$status

verify:
	KCNH2_REGISTRY=$${KCNH2_REGISTRY:-$(CURDIR)/data/private/registry.yaml} $(PYTHON) -m pytest -q -p no:cacheprovider tests/private

list:
	$(PYTHON) tools/run_pipeline.py list
