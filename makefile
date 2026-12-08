# CMSE Project Commands
#
# Run:
#   make help

# Variables
PACKAGE = FROG_NEW.py
ENV_NAME = FROG_ENV
PYTHON_VERSION = 3.11

# Use conda run so commands execute inside the target environment reliably
CONDA_RUN = conda run -n $(ENV_NAME)

.PHONY: help init kernel lab notebook clean lint format test type docs check check-full

init:
	@echo "Creating Conda environment: $(ENV_NAME)..."
	conda create -n $(ENV_NAME) python=$(PYTHON_VERSION) -y
	@echo "Installing dependencies and ipykernel..."
	$(CONDA_RUN) conda install -y ipykernel jupyterlab numpy scipy matplotlib
	conda env update -n $(ENV_NAME) -f environment.yml
	@$(MAKE) kernel
	@echo "\nSetup complete! Activate your environment with: conda activate $(ENV_NAME)"

kernel:
	@echo "Registering Jupyter kernel..."
	$(CONDA_RUN) python -m ipykernel install --user --name=$(ENV_NAME) --display-name "Python ($(ENV_NAME))"

lab:
	$(CONDA_RUN) jupyter lab

notebook:
	$(CONDA_RUN) jupyter notebook

lint:
	$(CONDA_RUN) ruff check .

format:
	$(CONDA_RUN) ruff format .

test:
	$(CONDA_RUN) pytest -v

type:
	$(CONDA_RUN) mypy $(PACKAGE)

docs:
	rm -rf docs
	$(CONDA_RUN) pdoc -o docs $(PACKAGE)

check: lint test

check-full: lint type test

clean:
	@echo "Removing Jupyter kernel, Conda environment, and cache files..."
	-jupyter kernelspec uninstall -f $(ENV_NAME)
	conda env remove -n $(ENV_NAME) -y
	rm -rf docs .pytest_cache .mypy_cache .ruff_cache
	find . -type d -name __pycache__ -exec rm -rf {} +

help:
	@echo ""
	@echo "Available commands:"
	@echo ""
	@echo "  make init        - Create Conda environment, install packages, and register kernel"
	@echo "  make lab         - Launch JupyterLab"
	@echo "  make notebook    - Launch Jupyter Notebook"
	@echo "  make lint        - Check code with Ruff"
	@echo "  make format      - Format code with Ruff"
	@echo "  make test        - Run tests with Pytest"
	@echo "  make type        - Run type checks with MyPy"
	@echo "  make docs        - Build documentation with pdoc"
	@echo "  make check       - Run lint and tests"
	@echo "  make check-full  - Run lint, type checks, and tests"
	@echo "  make clean       - Remove environment, kernel, and generated files"
	@echo ""