# ============================================================
# did_book - setup.py
# Installs the Python packages used in the book
# ============================================================

import subprocess
import sys

def pip(*args):
    subprocess.check_call([sys.executable, "-m", "pip", "install", *args])

# ------------------------------------------------------------
# 1. SHARED DEPENDENCIES
# ------------------------------------------------------------

pip("numpy", "pandas", "scipy", "statsmodels", "matplotlib", "pyfixest")
pip("pyreadstat")   # reads .dta files

# ------------------------------------------------------------
# 2. PACKAGES BY CHAPTER
# (a package used in several chapters is listed once)
# ------------------------------------------------------------

# Chapter 4
pip("polars")
pip("torch")  # required by honestdid
pip("py-did-multiplegt-dyn")
pip("git+https://github.com/anzonyquispe/honestdid.git")

# Chapter 5
pip("git+https://github.com/Credible-Answers/py_twowayfeweights.git")

# Chapter 6
pip("csdid")

# Chapter 7
pip("nprobust")
pip("did-had")

# Chapter 8
pip("did-multiplegt-stat")

print("did_book: all Python packages installed.")

