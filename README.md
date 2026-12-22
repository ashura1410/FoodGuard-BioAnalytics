# FoodGuard-BioAnalytics

Prototype screening script and Streamlit view for checking food protein sequences against known allergen markers using Biopython and basic FSSAI / FAO-WHO Codex reference rules.

## Overview
While practicing sequence analysis and food-safety compliance checks, I wanted a small reproducible repo instead of scattered notebooks. It reads FASTA files, calculates basic physicochemical properties (`ProtParam`), runs local pairwise comparisons (`PairwiseAligner`), and flags sequences near or above the 35% identity heuristic.

## Files
- `app.py` - Streamlit app, scoring logic, Plotly charts, and CSV export
- `data/reference_allergens.fasta` - small starter reference set (peanut/milk examples)
- `data/sample_ingredients.fasta` - sample test sequences
- `requirements.txt` - Python dependencies

## Run locally
```bash
git clone [https://github.com/ashura1410/FoodGuard-BioAnalytics.git](https://github.com/ashura1410/FoodGuard-BioAnalytics.git)
cd FoodGuard-BioAnalytics
pip install -r requirements.txt
streamlit run app.py
