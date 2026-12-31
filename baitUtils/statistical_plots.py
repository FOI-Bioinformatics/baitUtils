#!/usr/bin/env python3

"""
statistical_plots.py

Main command for generating statistical plots from sequence statistics files.
Refactored from plot.py for better organization and maintainability.
"""

import argparse
import logging
import os
import sys

import pandas as pd

from baitUtils._version import __version__
from baitUtils.cli_utils import add_argument, add_logging_arguments, logging_kwargs
from baitUtils.logging_utils import ensure_logging
from baitUtils.plotting_utils import StatisticalPlotter, validate_columns


class PlotFileHandler:
    """Handles file operations for plotting command."""
    
    @staticmethod
    def open_params_file(filename: str) -> pd.DataFrame:
        """
        Open and read the parameters file into a pandas DataFrame.
        Supports both uncompressed and gzipped files.
        
        Args:
            filename: Path to the parameters file
            
        Returns:
            DataFrame containing the parameters
        """
        logging.info(f"Reading parameters file: {filename}")
        try:
            # IDs are text: numeric IDs would otherwise be plotted as a column
            # (read_csv infers gzip from the .gz suffix)
            df = pd.read_csv(filename, sep='\t', dtype={'sequence_id': str})
            logging.info(f"Parameters file contains {len(df)} records.")
            return df
        except Exception as e:
            logging.error(f"Failed to read parameters file: {e}")
            raise
    
    @staticmethod
    def create_output_directory(directory: str) -> None:
        """
        Create the output directory if it doesn't exist.
        
        Args:
            directory: Path to the output directory
        """
        if not os.path.exists(directory):
            try:
                os.makedirs(directory)
                logging.info(f"Created output directory: {directory}")
            except Exception as e:
                logging.error(f"Failed to create output directory '{directory}': {e}")
                raise
        else:
            logging.info(f"Output directory already exists: {directory}")


class PlotCommandProcessor:
    """Processes the plot command with all its options."""
    
    def __init__(self):
        """Initialize the plot command processor."""
        self.plotter = StatisticalPlotter()
        self.file_handler = PlotFileHandler()
    
    def process_command(self, args) -> None:
        """
        Process the plot command with given arguments.
        
        Args:
            args: Parsed command-line arguments
        """
        # Set up logging
        ensure_logging(**logging_kwargs(args))
        
        # Create output directory
        self.file_handler.create_output_directory(args.outdir)
        
        # Load data
        df = self.file_handler.open_params_file(args.input)
        
        # Validate color column
        if args.color:
            self._validate_color_column(df, args.color)
        
        # Validate and select columns to plot
        selected_columns = validate_columns(df, args.columns, args.plot_type)
        
        # Generate plots
        self.plotter.plot_statistics(
            df=df,
            columns=selected_columns,
            plot_types=args.plot_type,
            color_col=args.color,
            outdir=args.outdir,
            file_format=args.format
        )
        
        logging.info("All plots have been generated successfully.")
    
    def _setup_logging(self, enable_debug: bool) -> None:
        """Configure logging."""
        ensure_logging(verbose=enable_debug)
    
    def _validate_color_column(self, df: pd.DataFrame, color_col: str) -> None:
        """Validate and prepare color column for plotting."""
        if color_col not in df.columns:
            logging.error(f"Color column '{color_col}' not found in parameters file.")
            raise ValueError(f"Color column '{color_col}' not found")
        
        if not isinstance(df[color_col].dtype, pd.CategoricalDtype) and \
           not pd.api.types.is_object_dtype(df[color_col]):
            logging.warning(f"Color column '{color_col}' is not categorical. "
                           f"Converting to category.")
            df[color_col] = df[color_col].astype('category')



def add_arguments(parser: argparse.ArgumentParser) -> None:
    """Add command-line arguments for statistical plotting."""
    parser.add_argument('--version', action='version', version=f"baitUtils plot {__version__}")
    
    # Input/Output
    add_argument(parser, '-i', '--input', required=True,
                 help='Statistics table written by the stats command (.tsv or .tsv.gz)')
    add_argument(parser, '-o', '--output', dest='outdir', default='plots', aliases=('--outdir',),
                 help='Output directory for plots (default: plots)')
    
    # Plot configuration
    parser.add_argument('--columns', nargs='+',
                        help='List of columns to plot. If not specified, '
                             'all numeric columns will be plotted.')
    add_argument(parser, '--plot-type', dest='plot_type', nargs='+', aliases=('--plot_type',),
                 choices=['histogram', 'boxplot', 'scatterplot',
                          'violinplot', 'densityplot', 'heatmap',
                          'pairplot', 'swarmplot', 'jointplot',
                          'boxenplot', 'pca'],
                 default=['histogram'],
                 help='Type of plots to generate (default: histogram)')
    parser.add_argument('--color', choices=['kept'],
                        help='Column to use for colouring the plots '
                             '(the kept flag written by the stats command).')
    parser.add_argument('--format', choices=['png', 'pdf', 'svg'],
                        default='png',
                        help='Output file format for the plots (default: png)')
    
    add_logging_arguments(parser, verbose_aliases=('-l', '--log'))

def main(args) -> None:
    """Main function for statistical plotting command."""
    processor = PlotCommandProcessor()
    try:
        processor.process_command(args)
    except Exception as e:
        logging.error(f"Plot generation failed: {e}")
        sys.exit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description='Generate statistical plots from sequence statistics file.'
    )
    add_arguments(parser)
    args = parser.parse_args()
    main(args)