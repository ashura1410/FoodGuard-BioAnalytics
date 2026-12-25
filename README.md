# FoodGuard-BioAnalytics

Live App: [foodguard-bioanalytics.streamlit.app](https://foodguard-bioanalytics.streamlit.app/)

Streamlit web app for in-silico screening of food protein FASTA sequences against known allergen markers using Biopython and basic FSSAI / FAO-WHO Codex reference rules.

## What It Does
- Parses custom uploaded or built-in `.fasta` / `.fa` protein sequences.
- Calculates physicochemical properties (`MW`, `pI`, `GRAVY`) via Biopython `ProtParam`.
- Compares sequences against reference allergen markers using local pairwise alignment (`PairwiseAligner`) and flags sequences near or above the **35% identity cutoff**.
- Visualizes risk classification and protein properties with interactive Plotly charts.
- Exports screening results as a downloadable CSV report (`screening_results.csv`).
- Uses a scheduled GitHub Actions workflow (`keep_awake.yml`) to ping the Streamlit health endpoint every 6 hours.

## Repository Structure
- `app.py` — Streamlit UI, scoring pipeline, Plotly charts, and CSV export
- `src/scorer.py` — Allergen scoring module
- `data/reference_allergens.fasta` — Reference allergen FASTA sequences
- `data/sample_ingredients.fasta` — Sample test ingredient sequences
- `.github/workflows/keep_awake.yml` — Scheduled keep-alive ping workflow
- `requirements.txt` — Python dependencies

## Run Locally
```bash
git clone [https://github.com/ashura1410/FoodGuard-BioAnalytics.git](https://github.com/ashura1410/FoodGuard-BioAnalytics.git)
cd FoodGuard-BioAnalytics
pip install -r requirements.txt
streamlit run app.py
