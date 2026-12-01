PYTHON ?= python3
PORT ?= 8501

.PHONY: setup pipeline dashboard test

setup:
	$(PYTHON) -m pip install -r requirements.txt -r dashboard/requirements.txt

pipeline:
	$(PYTHON) load_data.py
	$(PYTHON) run_pipeline.py

dashboard:
	$(PYTHON) -m streamlit run dashboard/app.py --server.address 0.0.0.0 --server.port $(PORT) --server.headless true

test:
	$(PYTHON) -m pytest -q
