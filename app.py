#app.py

import streamlit as st
import pandas as pd
import numpy as np
import plotly.express as px
import plotly.graph_objects as go
import os
import subprocess
from pathlib import Path
import warnings
from datetime import datetime
warnings.filterwarnings('ignore')

# Try to import MS analysis libraries
try:
    import pyteomics.mzml as mzml
    PYTEOMICS_AVAILABLE = True
except ImportError:
    PYTEOMICS_AVAILABLE = False

# Set page config
st.set_page_config(
    page_title="ProteomeTools Pipeline",
    page_icon="🧬",
    layout="wide"
)

# Custom CSS
st.markdown("""
<style>
    .main-header {
        font-size: 2.5rem;
        color: #1f77b4;
        text-align: center;
        margin-bottom: 2rem;
    }
    .success-box {
        background-color: #d4edda;
        border: 1px solid #c3e6cb;
        border-radius: 0.25rem;
        padding: 0.75rem;
        margin: 0.5rem 0;
    }
    .warning-box {
        background-color: #fff3cd;
        border: 1px solid #ffeaa7;
        border-radius: 0.25rem;
        padding: 0.75rem;
        margin: 0.5rem 0;
    }
    .info-box {
        background-color: #d1ecf1;
        border: 1px solid #bee5eb;
        border-radius: 0.25rem;
        padding: 0.75rem;
        margin: 0.5rem 0;
    }
</style>
""", unsafe_allow_html=True)

# Main title
st.markdown('<h1 class="main-header">🧬 ProteomeTools Pipeline - Convert & Analyze</h1>', unsafe_allow_html=True)

# Configuration
TRFP_COMMAND = "thermorawfileparser"
BASE_PATH = Path(".")
RAW_FILES_PATH = BASE_PATH / "raw_files"
MZML_PATH = BASE_PATH / "mzml_files"
MZML_PATH.mkdir(exist_ok=True)

# Tool status check
def check_tools():
    """Check if required tools are available"""
    tools = {}
    
    # ThermoRawFileParser
    try:
        result = subprocess.run([TRFP_COMMAND], capture_output=True, text=True, timeout=5)
        tools['ThermoRawFileParser'] = "usage is:" in result.stderr.lower() or result.returncode == 255
    except:
        tools['ThermoRawFileParser'] = False
    
    tools['pyteomics'] = PYTEOMICS_AVAILABLE
    return tools

# Helper functions
def get_file_info(file_path):
    """Get basic file information"""
    file_size = file_path.stat().st_size if file_path.exists() else 0
    modified_time = datetime.fromtimestamp(file_path.stat().st_mtime) if file_path.exists() else None
    
    return {
        'name': file_path.name,
        'size_mb': file_size / (1024 * 1024),
        'modified': modified_time.strftime('%Y-%m-%d %H:%M') if modified_time else 'Unknown',
        'path': str(file_path)
    }

def find_corresponding_mzml(raw_file_path):
    """Find corresponding mzML file for a RAW file"""
    raw_name = raw_file_path.stem
    possible_names = [f"{raw_name}.mzML", f"{raw_name}.mzML.gz"]
    
    for name in possible_names:
        mzml_path = MZML_PATH / name
        if mzml_path.exists():
            return mzml_path
    return None

def convert_raw_to_mzml(raw_file_path, output_dir, format_type="mzML", exclude_exception_data=True, gzip_output=False):
    """Convert RAW file to mzML using ThermoRawFileParser"""
    try:
        cmd = [
            TRFP_COMMAND,
            '-i', str(raw_file_path),
            '-o', str(output_dir),
            '-f', '1' if format_type == "mzML" else '2',
        ]
        
        if exclude_exception_data:
            cmd.append('-x')
        if gzip_output:
            cmd.append('-g')
        
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        
        if result.returncode == 0:
            return True, "Conversion successful"
        else:
            return False, f"Conversion failed: {result.stderr}"
            
    except subprocess.TimeoutExpired:
        return False, "Conversion timed out (>10 minutes)"
    except Exception as e:
        return False, f"Error: {str(e)}"

def analyze_mzml_basic(mzml_file, max_spectra=2000):
    """Basic analysis of single mzML file"""
    
    data = {
        'sample_name': mzml_file.stem,
        'spectra_count': 0,
        'ms1_count': 0,
        'ms2_count': 0,
        'tic_values': [],
        'rt_values': [],
        'peak_counts': [],
        'rt_range': [0, 0]
    }
    
    try:
        with mzml.MzML(str(mzml_file)) as reader:
            for i, spectrum in enumerate(reader):
                if i >= max_spectra:
                    break
                
                ms_level = spectrum.get('ms level', 1)
                
                # Get retention time
                scan_list = spectrum.get('scanList', {})
                scans = scan_list.get('scan', [])
                rt = scans[0].get('scan start time', 0) if scans else 0
                
                # Get intensity data
                intensity_array = spectrum.get('intensity array', [])
                
                if len(intensity_array) > 0:
                    data['spectra_count'] += 1
                    data['tic_values'].append(sum(intensity_array))
                    data['rt_values'].append(rt)
                    data['peak_counts'].append(len(intensity_array))
                    
                    if ms_level == 1:
                        data['ms1_count'] += 1
                    elif ms_level == 2:
                        data['ms2_count'] += 1
                    
                    # Update RT range
                    if data['rt_range'][0] == 0:
                        data['rt_range'] = [rt, rt]
                    else:
                        data['rt_range'][0] = min(data['rt_range'][0], rt)
                        data['rt_range'][1] = max(data['rt_range'][1], rt)
        
        return data, "Success"
        
    except Exception as e:
        return None, f"Error: {str(e)}"

# Check tool status
tools_status = check_tools()

# Sidebar
st.sidebar.title("🔧 Tool Status")
for tool, available in tools_status.items():
    status = "✅" if available else "❌"
    st.sidebar.markdown(f"{status} {tool}")

# Show current status in sidebar
st.sidebar.markdown("---")
st.sidebar.markdown("### 📊 Current Status")

# Count files
raw_count = len(list(Path('.').rglob('*.raw')))
mzml_count = len(list(MZML_PATH.glob('*.mzML*')))

st.sidebar.metric("RAW Files", raw_count)
st.sidebar.metric("mzML Files", mzml_count)
st.sidebar.write(f"**Output Directory:** {MZML_PATH}")

if mzml_count > 0:
    st.sidebar.success("Ready for analysis!")
else:
    st.sidebar.info("Convert RAW files first")

# Main tabs
tab1, tab2 = st.tabs(["🔄 Convert RAW Files", "📊 Analyze mzML Files"])

# TAB 1: RAW File Conversion
with tab1:
    st.markdown("## 🔄 RAW to mzML Conversion")
    
    if not tools_status['ThermoRawFileParser']:
        st.error("❌ ThermoRawFileParser not available!")
        st.info("Make sure ThermoRawFileParser is installed in your conda environment.")
    else:
        st.success("✅ ThermoRawFileParser is ready!")
    
    # Get RAW files
    raw_files = []
    for pool_dir in ['first_pools', 'second_pools', 'srm_pools']:
        pool_path = RAW_FILES_PATH / pool_dir
        if pool_path.exists():
            raw_files.extend(list(pool_path.glob('*.raw')))
    
    if raw_files:
        # Check conversion status
        files_needing_conversion = []
        files_already_converted = []
        
        file_status_data = []
        for raw_file in raw_files:
            raw_info = get_file_info(raw_file)
            corresponding_mzml = find_corresponding_mzml(raw_file)
            
            pool_type = 'First Pool' if 'first_pool' in str(raw_file) else \
                       'Second Pool' if 'second_pool' in str(raw_file) else \
                       'SRM Pool' if 'srm_pool' in str(raw_file) else 'Unknown'
            
            if corresponding_mzml:
                files_already_converted.append(raw_file)
                mzml_info = get_file_info(corresponding_mzml)
                status = "✅ Converted"
                mzml_size = f"{mzml_info['size_mb']:.1f}"
                mzml_file_name = corresponding_mzml.name
            else:
                files_needing_conversion.append(raw_file)
                status = "❌ Needs Conversion"
                mzml_size = "N/A"
                mzml_file_name = "N/A"
            
            file_status_data.append({
                'RAW File': raw_info['name'],
                'Pool Type': pool_type,
                'RAW Size (MB)': f"{raw_info['size_mb']:.1f}",
                'Status': status,
                'mzML File': mzml_file_name,
                'mzML Size (MB)': mzml_size
            })
        
        # Display file status
        st.markdown("### 📋 File Status")
        df_status = pd.DataFrame(file_status_data)
        st.dataframe(df_status, use_container_width=True)
        
        # Conversion summary
        col1, col2, col3 = st.columns(3)
        with col1:
            st.metric("Total RAW Files", len(raw_files))
        with col2:
            st.metric("Already Converted", len(files_already_converted))
        with col3:
            st.metric("Need Conversion", len(files_needing_conversion))
        
        # Show converted files in output directory
        st.markdown("### 📁 Output Directory Contents")
        mzml_files_in_dir = list(MZML_PATH.glob('*'))
        
        if mzml_files_in_dir:
            output_files_data = []
            total_output_size = 0
            
            for mzml_file in mzml_files_in_dir:
                if mzml_file.is_file():
                    file_info = get_file_info(mzml_file)
                    total_output_size += file_info['size_mb']
                    
                    # Determine file type
                    if mzml_file.suffix.lower() in ['.mzml', '.gz']:
                        file_type = "mzML"
                    else:
                        file_type = "Other"
                    
                    output_files_data.append({
                        'File Name': file_info['name'],
                        'Type': file_type,
                        'Size (MB)': f"{file_info['size_mb']:.1f}",
                        'Modified': file_info['modified']
                    })
            
            if output_files_data:
                df_output = pd.DataFrame(output_files_data)
                
                # Summary of output directory
                col1, col2, col3 = st.columns(3)
                with col1:
                    st.metric("Files in Output Dir", len(output_files_data))
                with col2:
                    mzml_count_dir = len([f for f in output_files_data if f['Type'] == 'mzML'])
                    st.metric("mzML Files", mzml_count_dir)
                with col3:
                    st.metric("Total Size (MB)", f"{total_output_size:.1f}")
                
                # Show files table
                st.dataframe(df_output, use_container_width=True)
                
                # Option to clear output directory
                if st.button("🗑️ Clear Output Directory", help="Delete all files in the mzML output directory"):
                    if st.session_state.get('confirm_clear', False):
                        try:
                            for file in mzml_files_in_dir:
                                if file.is_file():
                                    file.unlink()
                            st.success("✅ Output directory cleared!")
                            st.experimental_rerun()
                        except Exception as e:
                            st.error(f"Error clearing directory: {e}")
                        finally:
                            st.session_state.confirm_clear = False
                    else:
                        st.session_state.confirm_clear = True
                        st.warning("⚠️ Click again to confirm deletion of all files in output directory!")
            else:
                st.info("Output directory is empty")
        else:
            st.info("No files in output directory yet")
        
        # Conversion section
        st.markdown("### ⚙️ Conversion Options")
        
        # Conversion mode selection
        conversion_mode = st.radio(
            "Select conversion mode:",
            ["Convert only missing files", "Convert all files (overwrite existing)"],
            index=0
        )
        
        if conversion_mode == "Convert only missing files":
            available_files = files_needing_conversion
            mode_description = f"Will convert {len(files_needing_conversion)} files that don't have mzML versions"
        else:
            available_files = raw_files
            mode_description = f"Will convert all {len(raw_files)} files (existing mzML files will be overwritten)"
        
        st.info(mode_description)
        
        if available_files:
            col1, col2 = st.columns(2)
            
            with col1:
                selected_files = st.multiselect(
                    "Select files to convert:",
                    options=[f.name for f in available_files],
                    default=[]
                )
                
                convert_all = st.checkbox(f"Convert all {len(available_files)} files")
                if convert_all:
                    selected_files = [f.name for f in available_files]
            
            with col2:
                format_type = st.selectbox("Output format:", ["mzML", "Indexed mzML"], index=1)
                exclude_exception_data = st.checkbox("Exclude exception data", value=True)
                gzip_output = st.checkbox("Compress output (gzip)", value=False)
            
            # Show what will be converted
            if selected_files:
                st.markdown("#### 📋 Files to Convert:")
                for file_name in selected_files:
                    file_path = next(f for f in available_files if f.name == file_name)
                    file_info = get_file_info(file_path)
                    
                    # Check if this will overwrite
                    corresponding_mzml = find_corresponding_mzml(file_path)
                    overwrite_warning = " ⚠️ (will overwrite existing)" if corresponding_mzml else ""
                    
                    st.write(f"• {file_name} ({file_info['size_mb']:.1f} MB){overwrite_warning}")
            
            # Convert button
            if selected_files and st.button("🚀 Start Conversion", type="primary"):
                progress_bar = st.progress(0)
                status_text = st.empty()
                results_container = st.empty()
                
                conversion_results = []
                
                for i, file_name in enumerate(selected_files):
                    file_path = next(f for f in available_files if f.name == file_name)
                    
                    status_text.text(f"Converting {file_name}... ({i+1}/{len(selected_files)})")
                    
                    success, message = convert_raw_to_mzml(
                        file_path, MZML_PATH, format_type, exclude_exception_data, gzip_output
                    )
                    
                    conversion_results.append({
                        'File': file_name,
                        'Status': '✅ Success' if success else '❌ Failed',
                        'Message': message,
                        'Time': datetime.now().strftime('%H:%M:%S')
                    })
                    
                    progress_bar.progress((i + 1) / len(selected_files))
                    results_container.dataframe(pd.DataFrame(conversion_results), use_container_width=True)
                
                status_text.text("✅ Conversion completed!")
                
                # Final summary
                successful = sum(1 for r in conversion_results if '✅' in r['Status'])
                col1, col2, col3 = st.columns(3)
                with col1:
                    st.metric("Total", len(conversion_results))
                with col2:
                    st.metric("Successful", successful)
                with col3:
                    st.metric("Failed", len(conversion_results) - successful)
                
                # Refresh button
                if st.button("🔄 Refresh File Status"):
                    st.experimental_rerun()
        else:
            if conversion_mode == "Convert only missing files":
                st.markdown('<div class="success-box">✅ All RAW files have been converted!</div>', unsafe_allow_html=True)
            else:
                st.info("No RAW files available for conversion")
    else:
        st.warning("No RAW files found!")
        st.markdown('<div class="info-box">', unsafe_allow_html=True)
        st.markdown("**Expected directory structure:**")
        st.code("""
raw_files/
├── first_pools/
│   └── *.raw
├── second_pools/
│   └── *.raw
└── srm_pools/
    └── *.raw
        """)
        st.markdown('</div>', unsafe_allow_html=True)

# TAB 2: mzML Analysis (keeping the same as before)
with tab2:
    st.markdown("## 📊 mzML Quality Control Analysis")
    
    if not PYTEOMICS_AVAILABLE:
        st.error("❌ pyteomics library not available! Install with: pip install pyteomics")
    else:
        st.success("✅ Analysis libraries ready!")
    
    # Get available mzML files
    mzml_files = list(MZML_PATH.glob('*.mzML*'))
    
    if mzml_files:
        st.markdown(f"### 📁 Available mzML Files ({len(mzml_files)})")
        
        # File selection
        selected_files = st.multiselect(
            "Select mzML files for QC analysis:",
            options=[f.name for f in mzml_files],
            default=[f.name for f in mzml_files[:3]]  # Default to first 3
        )
        
        # Analysis settings
        col1, col2 = st.columns(2)
        with col1:
            max_spectra = st.slider("Max spectra per file", 500, 5000, 2000)
        with col2:
            show_details = st.checkbox("Show detailed plots", value=True)
        
        # Run analysis
        if selected_files and st.button("🚀 Run QC Analysis", type="primary"):
            
            progress_bar = st.progress(0)
            status_text = st.empty()
            
            all_results = []
            
            # Analyze each file
            for i, file_name in enumerate(selected_files):
                mzml_file = next(f for f in mzml_files if f.name == file_name)
                status_text.text(f"Analyzing {file_name}...")
                
                result, message = analyze_mzml_basic(mzml_file, max_spectra)
                
                if result:
                    all_results.append(result)
                else:
                    st.error(f"Failed to analyze {file_name}: {message}")
                
                progress_bar.progress((i + 1) / len(selected_files))
            
            status_text.text("✅ Analysis completed!")
            
            if all_results:
                # Create summary dataframe
                summary_data = []
                for result in all_results:
                    summary_data.append({
                        'Sample': result['sample_name'],
                        'Total Spectra': result['spectra_count'],
                        'MS1 Spectra': result['ms1_count'],
                        'MS2 Spectra': result['ms2_count'],
                        'RT Duration (min)': result['rt_range'][1] - result['rt_range'][0],
                        'Avg Peaks/Spectrum': np.mean(result['peak_counts']) if result['peak_counts'] else 0,
                        'Median TIC': np.median(result['tic_values']) if result['tic_values'] else 0,
                        'TIC CV (%)': (np.std(result['tic_values']) / np.mean(result['tic_values']) * 100) if result['tic_values'] else 0
                    })
                
                df_summary = pd.DataFrame(summary_data)
                
                # Display results
                st.markdown("## 📊 QC Results")
                
                # Summary metrics
                col1, col2, col3, col4 = st.columns(4)
                with col1:
                    st.metric("Samples Analyzed", len(all_results))
                with col2:
                    total_spectra = df_summary['Total Spectra'].sum()
                    st.metric("Total Spectra", total_spectra)
                with col3:
                    avg_spectra = df_summary['Total Spectra'].mean()
                    st.metric("Avg Spectra/Sample", f"{avg_spectra:.0f}")
                with col4:
                    avg_rt = df_summary['RT Duration (min)'].mean()
                    st.metric("Avg RT Duration", f"{avg_rt:.1f} min")
                
                # Summary table
                st.markdown("### 📋 Sample Summary")
                display_df = df_summary.copy()
                for col in ['Avg Peaks/Spectrum', 'Median TIC', 'TIC CV (%)']:
                    display_df[col] = display_df[col].round(1)
                st.dataframe(display_df, use_container_width=True)
                
                if show_details:
                    # Visualizations
                    col1, col2 = st.columns(2)
                    
                    with col1:
                        # Spectra count comparison
                        fig_spectra = px.bar(
                            df_summary,
                            x='Sample',
                            y='Total Spectra',
                            title='📊 Spectra Count per Sample',
                            color='Total Spectra',
                            color_continuous_scale='viridis'
                        )
                        fig_spectra.update_xaxes(tickangle=45)
                        st.plotly_chart(fig_spectra, use_container_width=True)
                    
                    with col2:
                        # TIC CV comparison
                        fig_cv = px.bar(
                            df_summary,
                            x='Sample',
                            y='TIC CV (%)',
                            title='📈 TIC Variability per Sample',
                            color='TIC CV (%)',
                            color_continuous_scale='reds'
                        )
                        fig_cv.update_xaxes(tickangle=45)
                        fig_cv.add_hline(y=30, line_dash="dash", line_color="red", 
                                       annotation_text="High variability (30%)")
                        st.plotly_chart(fig_cv, use_container_width=True)
                    
                    # TIC distribution
                    st.markdown("### 📊 TIC Distribution")
                    
                    tic_data = []
                    for result in all_results:
                        for tic in result['tic_values']:
                            tic_data.append({
                                'Sample': result['sample_name'],
                                'TIC': tic,
                                'Log_TIC': np.log10(tic) if tic > 0 else 0
                            })
                    
                    tic_df = pd.DataFrame(tic_data)
                    
                    fig_tic = px.box(
                        tic_df,
                        x='Sample',
                        y='Log_TIC',
                        title='📦 TIC Distribution (Log10)',
                        color='Sample'
                    )
                    fig_tic.update_xaxes(tickangle=45)
                    st.plotly_chart(fig_tic, use_container_width=True)
                    
                    # Chromatograms
                    st.markdown("### 📈 Base Peak Chromatograms")
                    
                    chrom_data = []
                    for result in all_results:
                        rt_values = np.array(result['rt_values'])
                        tic_values = np.array(result['tic_values'])
                        
                        if len(rt_values) > 0:
                            # Bin the data for smoother visualization
                            rt_bins = np.linspace(rt_values.min(), rt_values.max(), 100)
                            binned_tic = []
                            
                            for i in range(len(rt_bins) - 1):
                                mask = (rt_values >= rt_bins[i]) & (rt_values < rt_bins[i + 1])
                                if np.any(mask):
                                    binned_tic.append(np.max(tic_values[mask]))
                                else:
                                    binned_tic.append(0)
                            
                            for rt, tic in zip(rt_bins[:-1], binned_tic):
                                chrom_data.append({
                                    'Sample': result['sample_name'],
                                    'RT (min)': rt,
                                    'Intensity': tic
                                })
                    
                    if chrom_data:
                        chrom_df = pd.DataFrame(chrom_data)
                        
                        fig_chrom = px.line(
                            chrom_df,
                            x='RT (min)',
                            y='Intensity',
                            color='Sample',
                            title='📈 Base Peak Chromatograms'
                        )
                        st.plotly_chart(fig_chrom, use_container_width=True)
                
                # QC flags
                st.markdown("### 🚨 QC Flags")
                
                issues = []
                
                # Check for issues
                low_spectra = df_summary[df_summary['Total Spectra'] < df_summary['Total Spectra'].quantile(0.5)]
                if not low_spectra.empty:
                    issues.append(f"⚠️ Low spectra count: {', '.join(low_spectra['Sample'].tolist())}")
                
                high_cv = df_summary[df_summary['TIC CV (%)'] > 30]
                if not high_cv.empty:
                    issues.append(f"⚠️ High TIC variability: {', '.join(high_cv['Sample'].tolist())}")
                
                short_runs = df_summary[df_summary['RT Duration (min)'] < df_summary['RT Duration (min)'].quantile(0.5)]
                if not short_runs.empty:
                    issues.append(f"⚠️ Short RT duration: {', '.join(short_runs['Sample'].tolist())}")
                
                if issues:
                    for issue in issues:
                        st.warning(issue)
                else:
                    st.success("✅ No major QC issues detected!")
                
                # Download results
                csv_data = df_summary.to_csv(index=False)
                st.download_button(
                    label="📥 Download QC Results",
                    data=csv_data,
                    file_name=f"qc_results_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv",
                    mime="text/csv"
                )
        
        else:
            st.info("👆 Select mzML files and click 'Run QC Analysis' to start.")
    
    else:
        st.warning("No mzML files found! Convert RAW files first using the conversion tab.")

# Footer
st.markdown("---")
st.markdown("**ProteomeTools Pipeline** | Convert RAW files and perform QC analysis | Built with Streamlit")
