# ProteomeTools Pipeline - Convert & Analyze

A Streamlit web application for converting mass spectrometry RAW files to mzML format and performing quality control analysis on proteomics data.

## Features

###  RAW File Conversion
- Convert Thermo RAW files to mzML format using ThermoRawFileParser
- Batch processing with progress tracking
- Support for compressed output (gzip)
- Smart conversion (skip already converted files or overwrite all)
- File status monitoring and management

###  Quality Control Analysis
- Basic mzML file analysis using pyteomics
- Generate QC metrics and visualizations
- Interactive plots with Plotly
- Export results to CSV
- Automated QC flagging for potential issues

## Prerequisites

### Required Software
- Python 3.7+
- ThermoRawFileParser (must be available in PATH)
- Conda/Mamba (recommended for environment management)

