# Default recipe to display available commands.
_:
  @just --list

# Format and lint, fixing what can be fixed.
lint:
  ruff format
  ruff check --fix

# Lint without changing files (for CI).
lint-check:
  ruff format --check
  ruff check

# Build the documentation using Zensical
docs:
  uv run --with matplotlib docs/plots.py
  zensical build

# Run the test suite.
test:
  pytest

# Run a timing benchmark.
time:
  pytest -k timing -s
