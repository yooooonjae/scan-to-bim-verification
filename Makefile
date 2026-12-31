PYTHON ?= python3
.PHONY: verify demo test figures
verify:
	$(PYTHON) -B analysis/verify.py
demo:
	$(PYTHON) -B examples/wall_pair.py
test: verify demo
	$(PYTHON) -B analysis/tests.py
	$(PYTHON) -B analysis/test_budgets.py
figures:
	$(PYTHON) -B analysis/figures.py build/figures
