#!/usr/bin/env python3
"""
Optimized UMI-Corrected Gene × Cell Matrix Builder

Key improvements:
1. Assigns reads to BEST MATCHING gene (not all overlapping genes)
2. Requires 50% minimum overlap with gene exons
3. Filters for exon-only overlaps (not intergenic/intronic)
4. Faster processing with optimized data structures
5. Accurate UMI deduplication (one read per cell+gene+UMI)

This produces more accurate gene counts and runs significantly faster.
"""

import subprocess
import pandas as pd
import numpy as np
from collections import defaultdict, Counter
import time
import argparse
from typing import Dict, Set, List, Tuple, Optional
from scipy.sparse import csr_matrix
from scipy.io import mmwrite
import os
import re
from intervaltree import IntervalTree

class GTFParser:
    """Parse GTF annotation file and build gene interval trees"""
    
    def __init__(self, gtf_file: str):
        self.gtf_file = gtf_file
        self.gene_trees = {}  # chromosome -> IntervalTree (for exons only)
        self.gene_info = {}   # gene_id -> {gene_name, gene_type, etc.}
        
    def parse_gtf_attributes(self, attributes_str: str) -> Dict[str, str]:
        """Parse GTF attributes string into dictionary"""
        attributes = {}
        
        for attr in attributes_str.split(';'):
            attr = attr.strip()
            if attr and ' ' in attr:
                space_idx = attr.find(' ')
                key = attr[:space_idx].strip()
                value = attr[space_idx+1:].strip().strip('"')
                attributes[key] = value
        
        return attributes
    
    def load_gtf_annotation(self, feature_types: List[str] = ['exon']) -> None:
        """Load GTF annotation and build interval trees - EXONS ONLY for accuracy"""
        print(f"\n=== LOADING GTF ANNOTATION ===")
        print(f"Reading GTF file: {self.gtf_file}")
        print(f"Feature types: {', '.join(feature_types)}")
        
        genes_loaded = 0
        features_processed = 0
        
        try:
            with open(self.gtf_file, 'r') as f:
                for line_num, line in enumerate(f):
                    if line.startswith('#') or not line.strip():
                        continue
                    
                    fields = line.strip().split('\t')
                    if len(fields) < 9:
                        continue
                    
                    chromosome = fields[0]
                    feature_type = fields[2]
                    start = int(fields[3])
                    end = int(fields[4])
                    strand = fields[6]
                    attributes_str = fields[8]
                    
                    if feature_type not in feature_types:
                        continue
                    
                    features_processed += 1
                    attributes = self.parse_gtf_attributes(attributes_str)
                    
                    gene_id = attributes.get('gene_id', '')
                    gene_name = attributes.get('gene_name', gene_id)
                    gene_type = attributes.get('gene_type', 'unknown')
                    
                    if not gene_id:
                        continue
                    
                    if gene_id not in self.gene_info:
                        self.gene_info[gene_id] = {
                            'gene_name': gene_name,
                            'gene_type': gene_type,
                            'chromosome': chromosome,
                            'strand': strand
                        }
                        genes_loaded += 1
                    
                    if chromosome not in self.gene_trees:
                        self.gene_trees[chromosome] = IntervalTree()
                    
                    # Store exon intervals with gene info
                    self.gene_trees[chromosome][start-1:end] = {
                        'gene_id': gene_id,
                        'gene_name': gene_name,
                        'gene_type': gene_type,
                        'feature_type': feature_type,
                        'strand': strand,
                        'exon_length': end - start + 1
                    }
                    
                    if line_num % 100000 == 0 and line_num > 0:
                        print(f"  Processed {line_num:,} GTF lines, {features_processed:,} exons, {genes_loaded:,} genes")
        
        except Exception as e:
            raise RuntimeError(f"Failed to parse GTF file: {e}")
        
        print(f"GTF loading complete:")
        print(f"  Exons processed: {features_processed:,}")
        print(f"  Unique genes loaded: {genes_loaded:,}")
        print(f"  Chromosomes with annotation: {len(self.gene_trees):,}")
    
    def find_best_gene_match(self, chromosome: str, alignment_blocks: List[Tuple[int, int]]) -> Optional[str]:
        """
        Find the BEST matching gene for a read based on exon overlap.
        
        Returns gene_name of best match, or None if no sufficient match found.
        
        Criteria:
        1. Only considers exon overlaps (not introns/intergenic)
        2. Requires ≥50% of read length to overlap with exons
        3. Returns gene with maximum overlap
        """
        if chromosome not in self.gene_trees:
            return None
        
        # Calculate total read length
        total_read_length = sum(end - start for start, end in alignment_blocks)
        if total_read_length == 0:
            return None
        
        # Track overlap per gene
        gene_overlaps = defaultdict(int)  # gene_name -> total_overlap_bases
        
        # For each alignment block, find overlapping exons
        for block_start, block_end in alignment_blocks:
            overlapping_intervals = self.gene_trees[chromosome][block_start:block_end]
            
            for interval in overlapping_intervals:
                gene_data = interval.data
                gene_name = gene_data.get('gene_name', gene_data.get('gene_id', ''))
                
                if not gene_name:
                    continue
                
                # Calculate overlap between read block and exon
                overlap_start = max(block_start, interval.begin)
                overlap_end = min(block_end, interval.end)
                overlap_length = max(0, overlap_end - overlap_start)
                
                gene_overlaps[gene_name] += overlap_length
        
        if not gene_overlaps:
            return None
        
        # Find gene with maximum overlap
        best_gene = max(gene_overlaps.items(), key=lambda x: x[1])
        best_gene_name = best_gene[0]
        best_overlap = best_gene[1]
        
        # Apply 50% threshold
        overlap_percentage = (best_overlap / total_read_length) * 100
        
        if overlap_percentage >= 50.0:
            return best_gene_name
        else:
            return None

class UMICorrectedMatrixBuilder:
    """Build UMI-corrected gene × cell count matrix with optimized gene assignment"""
    
    def __init__(self, barcode_umi_file: str, bam_file: str, gtf_file: str):
        """
        Initialize UMI-corrected matrix builder
        
        Args:
            barcode_umi_file: TSV output from enhanced UMI finder
            bam_file: BAM file with genomic alignment information
            gtf_file: GTF annotation file for gene mapping
        """
        self.barcode_umi_file = barcode_umi_file
        self.bam_file = bam_file
        self.gtf_file = gtf_file
        
        # Data structures
        self.read_to_barcode_umi = {}  # read_name -> (cell_barcode, umi, barcode_umi)
        self.molecule_counts = defaultdict(int)  # (cell_barcode, gene_name, umi) -> count
        self.unique_cells = set()
        self.unique_genes = set()
        
        # Statistics
        self.stats = {
            'total_reads_processed': 0,
            'reads_with_barcodes': 0,
            'reads_assigned_to_genes': 0,
            'reads_below_50pct_threshold': 0,
            'reads_no_exon_overlap': 0,
            'unique_molecules': 0
        }
        
        # Initialize GTF parser
        self.gtf_parser = GTFParser(gtf_file)
        
        print(f"Initializing Optimized UMI-Corrected Matrix Builder:")
        print(f"  Barcode+UMI file: {barcode_umi_file}")
        print(f"  BAM file: {bam_file}")
        print(f"  GTF annotation: {gtf_file}")
        print(f"\n🎯 Key improvements:")
        print(f"  ✓ Best gene assignment (not all overlapping)")
        print(f"  ✓ 50% minimum overlap threshold")
        print(f"  ✓ Exon-only matching")
        print(f"  ✓ Optimized for speed")
    
    def load_barcode_umi_assignments_chunked(self, chunk_size: int = 1000000) -> None:
        """Load barcode+UMI assignments in chunks to save memory"""
        print(f"\n=== LOADING BARCODE+UMI ASSIGNMENTS ===")
        print(f"Processing in chunks of {chunk_size:,} reads...")
        
        try:
            total_reads = 0
            unique_barcode_umis = set()
            high_quality_count = 0
            
            # Process file in chunks
            for chunk_num, chunk_df in enumerate(pd.read_csv(self.barcode_umi_file, sep='\t', chunksize=chunk_size)):
                # Check required columns on first chunk
                if chunk_num == 0:
                    required_cols = ['cell_barcode', 'umi', 'barcode_umi', 'read_name']
                    missing_cols = [col for col in required_cols if col not in chunk_df.columns]
                    if missing_cols:
                        raise ValueError(f"Missing required columns: {missing_cols}")
                
                # Process chunk
                for _, row in chunk_df.iterrows():
                    read_name = row['read_name']
                    cell_barcode = row['cell_barcode']
                    umi = row['umi']
                    barcode_umi = row['barcode_umi']
                    
                    self.read_to_barcode_umi[read_name] = (cell_barcode, umi, barcode_umi)
                    self.unique_cells.add(cell_barcode)
                    unique_barcode_umis.add(barcode_umi)
                    
                    # Track UMI quality if available
                    if 'umi_quality_score' in chunk_df.columns and row['umi_quality_score'] >= 60:
                        high_quality_count += 1
                
                total_reads += len(chunk_df)
                
                # Progress report
                if chunk_num % 10 == 0:
                    print(f"  Processed {total_reads:,} reads, {len(self.unique_cells):,} unique cells")
            
            print(f"Barcode+UMI statistics:")
            print(f"  Total reads with barcode+UMI: {len(self.read_to_barcode_umi):,}")
            print(f"  Unique cell barcodes: {len(self.unique_cells):,}")
            print(f"  Unique barcode+UMI combinations: {len(unique_barcode_umis):,}")
            
            if high_quality_count > 0:
                print(f"  High-quality UMIs (≥60): {high_quality_count:,} ({high_quality_count/total_reads*100:.1f}%)")
                
        except Exception as e:
            raise RuntimeError(f"Failed to load barcode+UMI assignments: {e}")
    
    def parse_cigar_for_alignment_blocks(self, cigar: str, start_pos: int) -> List[Tuple[int, int]]:
        """Parse CIGAR string to get aligned blocks"""
        if not cigar or cigar == '*':
            return []
        
        blocks = []
        ref_pos = start_pos - 1  # Convert to 0-based
        
        cigar_pattern = re.findall(r'(\d+)([MIDNSHPX=])', cigar)
        block_start = ref_pos
        
        for length_str, operation in cigar_pattern:
            length = int(length_str)
            
            if operation in ['M', '=', 'X']:
                ref_pos += length
            elif operation == 'D':
                ref_pos += length
            elif operation == 'N':  # Intron/splice junction
                if ref_pos > block_start:
                    blocks.append((block_start, ref_pos))
                ref_pos += length
                block_start = ref_pos
            elif operation in ['I', 'S', 'H', 'P']:
                pass
        
        if ref_pos > block_start:
            blocks.append((block_start, ref_pos))
        
        return blocks
    
    def process_bam_and_build_molecules_streaming(self, progress_interval: int = 50000) -> None:
        """
        Process BAM file with optimized best-gene assignment.
        Builds molecule counts directly (no intermediate read_to_genes storage).
        """
        print(f"\n=== PROCESSING BAM WITH OPTIMIZED GENE ASSIGNMENT ===")
        print(f"Strategy: Best gene match with ≥50% exon overlap")
        
        cmd = ["samtools", "view", self.bam_file]
        process = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=8192)
        
        start_time = time.time()
        
        try:
            for line in process.stdout:
                self.stats['total_reads_processed'] += 1
                
                fields = line.strip().split('\t')
                if len(fields) < 11:
                    continue
                
                read_name = fields[0]
                flag = int(fields[1])
                chromosome = fields[2]
                start_pos = int(fields[3])
                cigar = fields[5]
                
                # Skip unmapped reads
                if flag & 0x4:
                    continue
                
                # Only process reads that have barcode+UMI
                if read_name not in self.read_to_barcode_umi:
                    continue
                
                self.stats['reads_with_barcodes'] += 1
                
                # Parse CIGAR to get alignment blocks
                alignment_blocks = self.parse_cigar_for_alignment_blocks(cigar, start_pos)
                
                if not alignment_blocks:
                    seq_length = len(fields[9]) if len(fields) > 9 else 1000
                    alignment_blocks = [(start_pos - 1, start_pos - 1 + seq_length)]
                
                # Find BEST matching gene (not all overlapping genes)
                best_gene = self.gtf_parser.find_best_gene_match(chromosome, alignment_blocks)
                
                if best_gene is None:
                    # Track why assignment failed
                    if chromosome not in self.gtf_parser.gene_trees:
                        self.stats['reads_no_exon_overlap'] += 1
                    else:
                        self.stats['reads_below_50pct_threshold'] += 1
                    continue
                
                # Successfully assigned to a gene
                self.stats['reads_assigned_to_genes'] += 1
                self.unique_genes.add(best_gene)
                
                # Get barcode and UMI
                cell_barcode, umi, barcode_umi = self.read_to_barcode_umi[read_name]
                
                # Build molecule key: ONE gene per read
                molecule_key = (cell_barcode, best_gene, umi)
                self.molecule_counts[molecule_key] = 1
                
                # Progress report
                if self.stats['total_reads_processed'] % progress_interval == 0:
                    elapsed = time.time() - start_time
                    rate = self.stats['total_reads_processed'] / elapsed
                    assignment_rate = (self.stats['reads_assigned_to_genes'] / 
                                     self.stats['reads_with_barcodes'] * 100 
                                     if self.stats['reads_with_barcodes'] > 0 else 0)
                    
                    print(f"  Processed {self.stats['total_reads_processed']:,} reads "
                          f"({assignment_rate:.1f}% assigned to genes) "
                          f"- {rate:.0f} reads/sec")
        
        finally:
            process.terminate()
            process.wait()
        
        elapsed = time.time() - start_time
        self.stats['unique_molecules'] = len(self.molecule_counts)
        
        print(f"\n✅ BAM processing complete:")
        print(f"  Total reads processed: {self.stats['total_reads_processed']:,}")
        print(f"  Reads with barcode+UMI: {self.stats['reads_with_barcodes']:,}")
        print(f"  Reads assigned to genes: {self.stats['reads_assigned_to_genes']:,} "
              f"({self.stats['reads_assigned_to_genes']/self.stats['reads_with_barcodes']*100:.1f}%)")
        print(f"  Reads below 50% threshold: {self.stats['reads_below_50pct_threshold']:,}")
        print(f"  Reads with no exon overlap: {self.stats['reads_no_exon_overlap']:,}")
        print(f"  Unique genes detected: {len(self.unique_genes):,}")
        print(f"  Unique molecules: {self.stats['unique_molecules']:,}")
        print(f"  Processing time: {elapsed/60:.1f} minutes ({elapsed:.1f} seconds)")
        print(f"  Speed: {self.stats['total_reads_processed']/elapsed:.0f} reads/sec")
        
        # Calculate TRUE duplication rate
        if self.stats['reads_assigned_to_genes'] > 0:
            dup_rate = ((self.stats['reads_assigned_to_genes'] - self.stats['unique_molecules']) / 
                       self.stats['reads_assigned_to_genes'] * 100)
            print(f"\n📊 TRUE PCR duplication rate: {dup_rate:.1f}%")
            print(f"  (Reads with genes: {self.stats['reads_assigned_to_genes']:,} → "
                  f"Unique molecules: {self.stats['unique_molecules']:,})")
    
    def build_umi_corrected_matrix(self) -> Tuple[csr_matrix, List[str], List[str]]:
        """Build UMI-corrected gene × cell count matrix"""
        print(f"\n=== BUILDING UMI-CORRECTED COUNT MATRIX ===")
        
        if not self.molecule_counts:
            raise RuntimeError("No molecule counts found - cannot build matrix")
        
        # Create sorted lists for consistent ordering
        sorted_genes = sorted(list(self.unique_genes))
        sorted_cells = sorted(list(self.unique_cells))
        
        print(f"Matrix dimensions: {len(sorted_genes):,} genes × {len(sorted_cells):,} cells")
        
        # Create gene and cell indices
        gene_to_idx = {gene: idx for idx, gene in enumerate(sorted_genes)}
        cell_to_idx = {cell: idx for idx, cell in enumerate(sorted_cells)}
        
        # Count molecules per gene per cell
        gene_cell_counts = defaultdict(lambda: defaultdict(int))
        
        for (cell_barcode, gene, umi), count in self.molecule_counts.items():
            gene_cell_counts[gene][cell_barcode] += count
        
        # Build sparse matrix
        row_indices = []
        col_indices = []
        data = []
        
        for gene, cell_counts in gene_cell_counts.items():
            if gene not in gene_to_idx:
                continue
                
            gene_idx = gene_to_idx[gene]
            
            for cell_barcode, count in cell_counts.items():
                if cell_barcode not in cell_to_idx:
                    continue
                    
                cell_idx = cell_to_idx[cell_barcode]
                
                row_indices.append(gene_idx)
                col_indices.append(cell_idx)
                data.append(count)
        
        # Create sparse matrix (genes × cells)
        count_matrix = csr_matrix(
            (data, (row_indices, col_indices)),
            shape=(len(sorted_genes), len(sorted_cells)),
            dtype=np.int32
        )
        
        # Matrix statistics
        total_molecules = count_matrix.sum()
        non_zero_entries = count_matrix.nnz
        sparsity = (1 - non_zero_entries / (count_matrix.shape[0] * count_matrix.shape[1])) * 100
        
        print(f"UMI-corrected count matrix statistics:")
        print(f"  Total molecule counts: {total_molecules:,}")
        print(f"  Non-zero entries: {non_zero_entries:,}")
        print(f"  Sparsity: {sparsity:.1f}%")
        print(f"  Average molecules per cell: {total_molecules/len(sorted_cells):.1f}")
        print(f"  Average genes per cell: {non_zero_entries/len(sorted_cells):.1f}")
        
        return count_matrix, sorted_genes, sorted_cells
    
    def save_matrix(self, count_matrix: csr_matrix, genes: List[str], cells: List[str], 
                   output_prefix: str) -> None:
        """Save UMI-corrected count matrix and metadata"""
        print(f"\n=== SAVING MATRIX FILES ===")
        
        # Save matrix in Matrix Market format (.mtx)
        matrix_file = f"{output_prefix}_umi_corrected_matrix.mtx"
        mmwrite(matrix_file, count_matrix)
        print(f"✅ Count matrix: {matrix_file}")
        
        # Save gene names
        genes_file = f"{output_prefix}_genes.txt"
        with open(genes_file, 'w') as f:
            for gene in genes:
                f.write(f"{gene}\n")
        print(f"✅ Gene names: {genes_file} ({len(genes):,} genes)")
        
        # Save cell barcodes
        cells_file = f"{output_prefix}_cells.txt"
        with open(cells_file, 'w') as f:
            for cell in cells:
                f.write(f"{cell}\n")
        print(f"✅ Cell barcodes: {cells_file} ({len(cells):,} cells)")
        
        # Save detailed summary
        summary_file = f"{output_prefix}_summary.txt"
        with open(summary_file, 'w') as f:
            f.write(f"OPTIMIZED UMI-CORRECTED GENE × CELL COUNT MATRIX\n")
            f.write(f"{'='*70}\n\n")
            
            f.write(f"ASSIGNMENT STRATEGY:\n")
            f.write(f"  ✓ Best gene match (not all overlapping genes)\n")
            f.write(f"  ✓ Minimum 50% read overlap with exons\n")
            f.write(f"  ✓ Exon-only matching (no introns/intergenic)\n")
            f.write(f"  ✓ One gene per read (no double-counting)\n\n")
            
            f.write(f"MATRIX DIMENSIONS:\n")
            f.write(f"  Genes: {count_matrix.shape[0]:,}\n")
            f.write(f"  Cells: {count_matrix.shape[1]:,}\n")
            f.write(f"  Total molecules: {count_matrix.sum():,}\n")
            f.write(f"  Non-zero entries: {count_matrix.nnz:,}\n")
            f.write(f"  Sparsity: {(1 - count_matrix.nnz / (count_matrix.shape[0] * count_matrix.shape[1])) * 100:.1f}%\n\n")
            
            f.write(f"PROCESSING STATISTICS:\n")
            f.write(f"  Total reads processed: {self.stats['total_reads_processed']:,}\n")
            f.write(f"  Reads with barcode+UMI: {self.stats['reads_with_barcodes']:,}\n")
            f.write(f"  Reads assigned to genes: {self.stats['reads_assigned_to_genes']:,}\n")
            f.write(f"  Reads below 50% threshold: {self.stats['reads_below_50pct_threshold']:,}\n")
            f.write(f"  Reads with no exon overlap: {self.stats['reads_no_exon_overlap']:,}\n")
            f.write(f"  Unique molecules: {self.stats['unique_molecules']:,}\n")
            
            if self.stats['reads_assigned_to_genes'] > 0:
                dup_rate = ((self.stats['reads_assigned_to_genes'] - self.stats['unique_molecules']) / 
                           self.stats['reads_assigned_to_genes'] * 100)
                f.write(f"  PCR duplication rate: {dup_rate:.1f}%\n")
            
            f.write(f"\nOUTPUT FILES:\n")
            f.write(f"  Matrix: {matrix_file}\n")
            f.write(f"  Genes: {genes_file}\n")
            f.write(f"  Cells: {cells_file}\n")
        
        print(f"✅ Summary: {summary_file}")
        print(f"\n🎉 Success! Matrix files ready for downstream analysis.")


def main():
    parser = argparse.ArgumentParser(
        description="Build optimized UMI-corrected gene × cell count matrix",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Key improvements over original version:
  • Assigns reads to BEST matching gene (not all overlapping)
  • Requires 50% minimum overlap with exons
  • Only considers exon overlaps (more accurate)
  • Faster processing (fewer gene assignments)
  • No double-counting of reads across genes
  • True PCR duplication rate calculation
        """
    )
    parser.add_argument("barcode_umi_file", help="TSV file from enhanced UMI finder")
    parser.add_argument("bam_file", help="BAM file with genomic alignments")
    parser.add_argument("gtf_file", help="GTF annotation file")
    parser.add_argument("-o", "--output-prefix", default="optimized_umi_matrix",
                       help="Output prefix for matrix files (default: optimized_umi_matrix)")
    parser.add_argument("--progress-interval", type=int, default=50000,
                       help="Progress report interval (default: 50000)")
    
    args = parser.parse_args()
    
    print(f"🧬 OPTIMIZED UMI-CORRECTED GENE × CELL MATRIX BUILDER")
    print(f"{'='*70}")
    
    # Check dependencies
    try:
        from intervaltree import IntervalTree
    except ImportError:
        print("❌ ERROR: intervaltree package required")
        print("Install with: pip install intervaltree")
        return 1
    
    # Initialize builder
    builder = UMICorrectedMatrixBuilder(args.barcode_umi_file, args.bam_file, args.gtf_file)
    
    # Load GTF annotation (EXONS ONLY)
    builder.gtf_parser.load_gtf_annotation(['exon'])
    
    # Load barcode+UMI assignments
    builder.load_barcode_umi_assignments_chunked()
    
    # Process BAM with optimized gene assignment
    builder.process_bam_and_build_molecules_streaming(args.progress_interval)
    
    # Build UMI-corrected count matrix
    count_matrix, genes, cells = builder.build_umi_corrected_matrix()
    
    # Save matrix files
    builder.save_matrix(count_matrix, genes, cells, args.output_prefix)
    
    print(f"\n✨ COMPLETE!")
    print(f"💡 This matrix has:")
    print(f"   • No multi-gene double-counting")
    print(f"   • Accurate PCR duplicate removal")
    print(f"   • Only high-confidence gene assignments (≥50% exon overlap)")
    print(f"   • True molecule counts per gene per cell")


if __name__ == "__main__":
    main()
