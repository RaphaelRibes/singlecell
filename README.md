# Project 1: Single-Cell Analysis of CAFs

This project uses **Pixi** for environment management and **R Markdown** for analysis and reporting.

## Prerequisites

- [Pixi](https://prefix.dev/) must be installed on your system.

## Setup & Running

1. **Initialize Environment & Generate Report:**
    Run the following command in the project root. This will automatically install all R dependencies (Seurat, tidyverse, etc.) in an isolated environment and render the report.

    ```bash
    pixi run build-report
    ```

2. **Output:**
    The final report will be generated as `project1_report.html` in this directory.

## Project Structure

- `pixi.toml`: Configuration file defining the environment and tasks.
- `project1_report.Rmd`: The R Markdown source file for the analysis.
- `render_report.R`: Helper script to render the report.
- `CAFs/`: Directory containing input expression matrices and annotations.
