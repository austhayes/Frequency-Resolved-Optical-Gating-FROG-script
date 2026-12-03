# CMSE Project Commands
#
# Run:
#     make help
#
# after activating your environment.

PACKAGE = FROG.py

# Variables
ENV_NAME = FROG_ENV
PYTHON_VERSION = 3.11

# Use conda run so commands execute inside the target environment reliably
CONDA_RUN = conda run -n $(FROG_ENV)

.PHONY: help init kernel lab notebook clean

init:
	@echo "Creating Conda environment: $(FROG_ENV)..."
	conda create -n $(FROG_ENV) python=$(PYTHON_VERSION) -y
	@echo "Installing dependencies and ipykernel..."
	$(CONDA_RUN) conda install -y ipykernel jupyterlab numpy scipy matplotlib
    conda env update -n $(FROG_ENV) -f environment.yml
	@$(MAKE) kernel
	@echo "\nSetup complete! Activate your environment with: conda activate $(ENV_NAME)"

lint:
	ruff check .

format:
	ruff format .

test:
	pytest -v

type:
	mypy $(FROG.py)

docs:
	rm -rf docs
	pdoc -o docs $(FROG.py)

check: lint test

check-full: lint type test

kernel:
	@echo "Registering Jupyter kernel..."
	$(CONDA_RUN) python -m ipykernel install --user --name=$(FROG_ENV) --display-name "Python ($(FROG_ENV))"

lab:
	$(CONDA_RUN) jupyter lab

notebook:
	$(CONDA_RUN) jupyter notebook

clean:
	@echo "Removing Jupyter kernel and Conda environment..."
	-jupyter kernelspec uninstall -f $(FROG_ENV)
	conda env remove -n $(FROG_ENV) -y
	rm -rf docs
	rm -rf .pytest_cache
	rm -rf .mypy_cache
	rm -rf .ruff_cache
	find . -type d -name __pycache__ -exec rm -rf {} +

help:
	@echo ""
	@echo "Available commands:"
	@echo ""
    @echo "  make init      - Create Conda environment, install packages, and register Jupyter kernel"
	@echo "  make lab       - Launch JupyterLab"
	@echo "  make notebook  - Launch Jupyter Notebook"
	@echo "  make clean     - Remove the Conda environment and Jupyter kernel"
	@echo "  make init       Create/update environment"
	@echo "  make lint       Check code with Ruff"
	@echo "  make format     Format code with Ruff"
	@echo "  make test       Run tests"
	@echo "  make type       Run MyPy"
	@echo "  make docs       Build documentation"
	@echo "  make check      Run lint and tests"
	@echo "  make clean      Remove generated files"
	@echo ""
