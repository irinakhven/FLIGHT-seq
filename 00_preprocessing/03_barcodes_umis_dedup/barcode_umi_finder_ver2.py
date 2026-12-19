#!/usr/bin/env python3
"""
BLAZING FAST Barcode & UMI Finder - LINKER-BASED VERSION

Finds BD Rhapsody barcodes using GTGA...GACA linker pair detection.
Does NOT require BD primer (which is often absent in Flash-seq data).

Key features:
1. Linker-based detection (GTGA...GACA pattern)
2. Searches from read start (where barcodes typically are)
3. NO reversed CLS order searches (prevents duplicate cells)
4. K-mer indexing for speed
5. UMI extraction with quality scoring

BD Rhapsody Enhanced V2 structure:
[VB][CLS1]GTGA[CLS2]GACA[CLS3][polyT][transcript]

Expected: 10,000-30,000+ reads/sec on 32 cores
"""

import pysam
import pickle
import argparse
from collections import defaultdict, Counter
import time
import re
import numpy as np
from multiprocessing import Pool
from typing import Optional, Tuple, Set, Dict, List

# Global for workers
_FINDER = None


class LinkerBasedBarcodeFinder:
    """K-mer indexed barcode finder using GTGA...GACA linker detection"""
    
    # BD Rhapsody linkers
    LINKER1 = "GTGA"
    LINKER2 = "GACA"
    
    # Variable barcode options
    VB_OPTIONS = ["", "A", "GT", "TCA"]
    
    # Complement table for RC
    COMP = str.maketrans('ACGT', 'TGCA')
    
    def __init__(self, cls_file: str, max_err: int = 1, linker_err: int = 1,
                 search_start: int = 200, search_end: int = 2500):
        """
        Initialize linker-based barcode finder.
        
        Args:
            cls_file: Path to CLS sets pickle file
            max_err: Maximum errors per CLS sequence (default: 1)
            linker_err: Maximum errors in linkers (default: 1)
            search_start: Search first N bp of read (default: 200)
            search_end: Also search up to this position for longer reads (default: 2500)
        """
        self.max_err = max_err
        self.linker_err = linker_err
        self.search_start = search_start
        self.search_end = search_end
        
        print(f"Loading CLS sets from {cls_file}...")
        with open(cls_file, 'rb') as f:
            data = pickle.load(f)
            # Handle different pickle formats
            if 'CLS1' in data:
                cls1 = list(data['CLS1'])
                cls2 = list(data['CLS2'])
                cls3 = list(data['CLS3'])
            else:
                cls1 = list(data['cls1_set'])
                cls2 = list(data['cls2_set'])
                cls3 = list(data['cls3_set'])
        
        print(f"Building k-mer indices for {len(cls1)} CLS sequences per set...")
        
        # Build k-mer indices for fast lookup
        self.cls1_kmers = self._build_kmer_index(cls1, k=6)
        self.cls2_kmers = self._build_kmer_index(cls2, k=6)
        self.cls3_kmers = self._build_kmer_index(cls3, k=6)
        
        # Store sets for validation
        self.cls1_set = set(cls1)
        self.cls2_set = set(cls2)
        self.cls3_set = set(cls3)
        
        print(f"✅ Initialized LINKER-BASED barcode finder:")
        print(f"   - Max CLS errors: {max_err}")
        print(f"   - Linker errors: {linker_err}")
        print(f"   - Search region: 0-{search_start}bp (primary), up to {search_end}bp (extended)")
        print(f"   - BD primer required: NO (using linker detection)")
        print(f"   - Reversed CLS search: DISABLED (prevents duplicates)")
    
    def _build_kmer_index(self, seqs: List[str], k: int = 6) -> Dict[str, Set[str]]:
        """Build k-mer index for fast candidate lookup"""
        index = defaultdict(set)
        for seq in seqs:
            for i in range(len(seq) - k + 1):
                kmer = seq[i:i+k]
                index[kmer].add(seq)
        return dict(index)
    
    @staticmethod
    def _rc(seq: str) -> str:
        """Reverse complement"""
        return seq.translate(LinkerBasedBarcodeFinder.COMP)[::-1]
    
    @staticmethod
    def _hamming(s1: str, s2: str) -> int:
        """Hamming distance"""
        return sum(a != b for a, b in zip(s1, s2))
    
    @staticmethod
    def _calculate_umi_quality(umi: str, context_after_umi: str) -> float:
        """Calculate quality score for UMI"""
        if len(umi) != 8:
            return 0.0
        
        score = 100.0
        
        # Check for invalid bases
        valid_bases = set('ATGC')
        invalid_bases = sum(1 for base in umi if base not in valid_bases)
        score -= invalid_bases * 20
        
        # Check for homopolymer runs
        max_run = 1
        current_run = 1
        for i in range(1, len(umi)):
            if umi[i] == umi[i-1]:
                current_run += 1
                max_run = max(max_run, current_run)
            else:
                current_run = 1
        
        if max_run >= 6:
            score -= 30
        elif max_run >= 4:
            score -= 15
        elif max_run >= 3:
            score -= 5
        
        # Check for low complexity
        base_counts = Counter(umi)
        if len(base_counts) == 1:
            score -= 40
        elif len(base_counts) == 2:
            score -= 10
        
        # Bonus for polyA/T context after UMI
        if context_after_umi and len(context_after_umi) >= 8:
            if re.search(r'[AT]{6,}', context_after_umi[:20]):
                score += 15
        
        return max(0, score)
    
    @staticmethod
    def _extract_umi_directional(sequence: str, start_pos: int, direction: str = 'after') -> Optional[Tuple]:
        """Extract UMI in a specific direction and return with quality"""
        if direction == 'after':
            umi_start = start_pos
            umi_end = start_pos + 8
            
            if umi_end > len(sequence):
                return None
            
            umi_seq = sequence[umi_start:umi_end]
            
            # Get context after UMI
            context = ""
            if umi_end < len(sequence):
                context = sequence[umi_end:min(umi_end + 30, len(sequence))]
        else:  # before
            umi_end = start_pos
            umi_start = start_pos - 8
            
            if umi_start < 0:
                return None
            
            umi_seq = sequence[umi_start:umi_end]
            
            # Get context before UMI (reversed for quality check)
            context = ""
            if umi_start > 0:
                context = sequence[max(0, umi_start - 30):umi_start]
        
        # Check if valid
        if len(umi_seq) != 8 or not all(base in 'ATGCN' for base in umi_seq):
            return None
        
        umi_quality = LinkerBasedBarcodeFinder._calculate_umi_quality(umi_seq, context)
        
        return (umi_seq, umi_start, umi_quality, direction)
    
    @staticmethod
    def _extract_umi(sequence: str, barcode_start_pos: int, barcode_end_pos: int) -> Optional[Tuple]:
        """Extract and validate UMI from sequence - tries both directions"""
        # Try extracting UMI AFTER the barcode (towards 3' of read)
        umi_after = LinkerBasedBarcodeFinder._extract_umi_directional(sequence, barcode_end_pos, 'after')
        
        # Try extracting UMI BEFORE the barcode (towards 5' of read)
        umi_before = LinkerBasedBarcodeFinder._extract_umi_directional(sequence, barcode_start_pos, 'before')
        
        # Pick the best quality UMI
        if umi_after and umi_before:
            if umi_after[2] >= umi_before[2]:
                return umi_after
            else:
                return umi_before
        elif umi_after:
            return umi_after
        elif umi_before:
            return umi_before
        else:
            return None
    
    def _find_cls_fast(self, query: str, kmer_idx: Dict[str, Set[str]], 
                       cls_set: Set[str]) -> Tuple[Optional[str], int]:
        """Fast CLS lookup using k-mer index"""
        if len(query) != 9:
            return None, float('inf')
        
        # Check exact match first
        if query in cls_set:
            return query, 0
        
        if self.max_err == 0:
            return None, float('inf')
        
        # Use k-mer index to find candidates
        k = 6
        candidates = set()
        
        for i in range(len(query) - k + 1):
            kmer = query[i:i+k]
            if kmer in kmer_idx:
                candidates.update(kmer_idx[kmer])
        
        if not candidates:
            return None, float('inf')
        
        best_match = None
        best_err = self.max_err + 1
        
        for cand in candidates:
            err = self._hamming(query, cand)
            if err <= self.max_err and err < best_err:
                best_match = cand
                best_err = err
                if err == 0:
                    return best_match, 0
        
        if best_match:
            return best_match, best_err
        return None, float('inf')
    
    def _find_linker_pairs(self, seq: str, max_pos: int) -> List[Tuple[int, int]]:
        """Find all GTGA...GACA pairs with correct spacing (13bp apart)"""
        pairs = []
        
        # Find all GTGA positions
        gtga_positions = []
        start = 0
        while start < max_pos:
            pos = seq.find(self.LINKER1, start)
            if pos == -1 or pos >= max_pos:
                break
            gtga_positions.append(pos)
            start = pos + 1
        
        # For each GTGA, look for GACA at distance 13 (9bp CLS2 + 4bp)
        for gtga_pos in gtga_positions:
            expected_gaca_pos = gtga_pos + 13  # GTGA(4) + CLS2(9) = 13
            
            if expected_gaca_pos + 4 > len(seq):
                continue
            
            # Check if GACA is at expected position (allow 1 error)
            observed = seq[expected_gaca_pos:expected_gaca_pos + 4]
            if self._hamming(observed, self.LINKER2) <= self.linker_err:
                pairs.append((gtga_pos, expected_gaca_pos))
        
        return pairs
    
    def _validate_barcode_at_linker(self, seq: str, gtga_pos: int, gaca_pos: int) -> Optional[Dict]:
        """
        Validate BD barcode given linker positions.
        
        Structure: [VB][CLS1]GTGA[CLS2]GACA[CLS3]
        """
        # Extract CLS2 (between linkers)
        cls2_start = gtga_pos + 4
        cls2_seq = seq[cls2_start:cls2_start + 9]
        
        # Extract CLS3 (after GACA)
        cls3_start = gaca_pos + 4
        if cls3_start + 9 > len(seq):
            return None
        cls3_seq = seq[cls3_start:cls3_start + 9]
        
        # Validate CLS2 and CLS3 first (we know these positions are correct)
        cls2, e2 = self._find_cls_fast(cls2_seq, self.cls2_kmers, self.cls2_set)
        if cls2 is None:
            return None
        
        cls3, e3 = self._find_cls_fast(cls3_seq, self.cls3_kmers, self.cls3_set)
        if cls3 is None:
            return None
        
        # Now find VB + CLS1 before GTGA
        # Try each VB option
        for vb in self.VB_OPTIONS:
            vb_len = len(vb)
            cls1_start = gtga_pos - 9  # CLS1 is 9bp
            barcode_start = cls1_start - vb_len
            
            if barcode_start < 0:
                continue
            
            # Check VB
            if vb_len > 0:
                observed_vb = seq[barcode_start:barcode_start + vb_len]
                if observed_vb != vb:
                    continue
            
            # Extract and validate CLS1
            cls1_seq = seq[cls1_start:cls1_start + 9]
            cls1, e1 = self._find_cls_fast(cls1_seq, self.cls1_kmers, self.cls1_set)
            
            if cls1 is None:
                continue
            
            # Valid barcode found!
            barcode_end = cls3_start + 9
            total_errors = e1 + e2 + e3
            
            # Check for poly-T after barcode
            has_polyt = False
            if barcode_end + 10 < len(seq):
                polyt_region = seq[barcode_end:barcode_end + 30]
                has_polyt = bool(re.search(r'T{8,}', polyt_region))
            
            # Calculate linker errors
            l1_err = self._hamming(seq[gtga_pos:gtga_pos + 4], self.LINKER1)
            l2_err = self._hamming(seq[gaca_pos:gaca_pos + 4], self.LINKER2)
            
            # Extract UMI
            umi_result = self._extract_umi(seq, barcode_start, barcode_end)
            if umi_result:
                umi_seq, umi_start, umi_quality, umi_direction = umi_result
            else:
                umi_seq = "N/A"
                umi_start = -1
                umi_quality = 0.0
                umi_direction = "N/A"
            
            return {
                'vb': vb if vb else 'none',
                'cls1': cls1,
                'cls2': cls2,
                'cls3': cls3,
                'start_pos': barcode_start,
                'end_pos': barcode_end,
                'cls1_errors': e1,
                'cls2_errors': e2,
                'cls3_errors': e3,
                'linker1_errors': l1_err,
                'linker2_errors': l2_err,
                'total_errors': total_errors,
                'has_polyt': has_polyt,
                'umi': umi_seq,
                'umi_start': umi_start,
                'umi_quality': umi_quality,
                'umi_direction': umi_direction,
                'detection_method': 'linker_pair'
            }
        
        return None
    
    def _search_in_region(self, seq: str, start: int, end: int, orientation: str) -> Optional[Dict]:
        """Search for barcode in a specific region"""
        # Find linker pairs in this region
        pairs = self._find_linker_pairs(seq[start:end], end - start)
        
        # Adjust positions to full sequence coordinates
        pairs = [(p[0] + start, p[1] + start) for p in pairs]
        
        # Try to validate each pair (return first valid one)
        for gtga_pos, gaca_pos in pairs:
            result = self._validate_barcode_at_linker(seq, gtga_pos, gaca_pos)
            if result:
                result['orientation'] = orientation
                result['gtga_pos'] = gtga_pos
                return result
        
        return None
    
    def find(self, seq: str) -> Tuple[bool, Optional[Dict]]:
        """
        Find barcode in sequence using linker-based detection.
        
        Strategy:
        1. Search start of read (0-search_start bp) - most common location
        2. If not found, search extended region
        3. If not found, try RC of sequence
        """
        # Strategy 1: Search start of read (forward orientation)
        result = self._search_in_region(seq, 0, min(self.search_start, len(seq)), 'forward')
        if result:
            return True, result
        
        # Strategy 2: Search extended region if read is long enough
        if len(seq) > self.search_start:
            result = self._search_in_region(seq, self.search_start, 
                                           min(self.search_end, len(seq)), 'forward_extended')
            if result:
                return True, result
        
        # Strategy 3: Try RC of sequence
        seq_rc = self._rc(seq)
        
        result = self._search_in_region(seq_rc, 0, min(self.search_start, len(seq_rc)), 'reverse')
        if result:
            return True, result
        
        if len(seq_rc) > self.search_start:
            result = self._search_in_region(seq_rc, self.search_start,
                                           min(self.search_end, len(seq_rc)), 'reverse_extended')
            if result:
                return True, result
        
        return False, None


def init_worker(finder_data: Dict):
    """Initialize worker process with finder"""
    global _FINDER
    _FINDER = LinkerBasedBarcodeFinder.__new__(LinkerBasedBarcodeFinder)
    _FINDER.__dict__.update(finder_data)


def process_batch(batch: List[Tuple[str, str]]) -> Tuple[List[Dict], int, int]:
    """Process batch of reads in worker"""
    global _FINDER
    results = []
    
    for name, seq in batch:
        found, res = _FINDER.find(seq)
        if found:
            cell_barcode = f"{res['cls1']}-{res['cls2']}-{res['cls3']}"
            barcode_umi = f"{cell_barcode}|{res['umi']}"
            
            results.append({
                'cell_barcode': cell_barcode,
                'umi': res['umi'],
                'barcode_umi': barcode_umi,
                'read_name': name,
                'vb': res['vb'],
                'cls1': res['cls1'],
                'cls2': res['cls2'],
                'cls3': res['cls3'],
                'start_pos': res['start_pos'],
                'end_pos': res['end_pos'],
                'total_errors': res['total_errors'],
                'cls1_errors': res['cls1_errors'],
                'cls2_errors': res['cls2_errors'],
                'cls3_errors': res['cls3_errors'],
                'linker1_errors': res['linker1_errors'],
                'linker2_errors': res['linker2_errors'],
                'orientation': res['orientation'],
                'has_polyt': res['has_polyt'],
                'umi_start': res['umi_start'],
                'umi_quality': res['umi_quality'],
                'umi_direction': res['umi_direction'],
                'detection_method': res['detection_method']
            })
    
    return results, len(batch), len(results)


def read_bam_batches(bam_file: str, batch_size: int = 10000):
    """Read BAM file in batches"""
    batch = []
    with pysam.AlignmentFile(bam_file, "rb", check_sq=False) as bam:
        for read in bam:
            if read.query_sequence:
                batch.append((read.query_name, read.query_sequence))
                if len(batch) >= batch_size:
                    yield batch
                    batch = []
        if batch:
            yield batch


def process_parallel_streaming(bam_file: str, finder: LinkerBasedBarcodeFinder, 
                               workers: int, batch_size: int, source_name: str,
                               output_file: str):
    """Process BAM file with multiprocessing - STREAMING to disk to save RAM"""
    
    print(f"\n{'='*70}")
    print(f"PROCESSING: {source_name}")
    print(f"{'='*70}")
    print(f"Workers: {workers}, Batch size: {batch_size:,}")
    print(f"Streaming mode: Writing directly to {output_file}")
    print()
    
    finder_data = finder.__dict__.copy()
    
    # Statistics only - no storing full results!
    total_reads = 0
    total_barcodes = 0
    total_umis = 0
    cell_counts = Counter()  # Only store barcode -> count mapping
    
    # Statistics for final report
    stats = {
        'orientation': Counter(),
        'vb': Counter(),
        'errors': Counter(),
        'umi_direction': Counter(),
        'umi_qualities': [],
        'positions': [],
        'polyt_count': 0,
    }
    
    start = time.time()
    last_update = start
    last_reads = 0
    
    # Open output file for streaming writes
    with open(output_file, 'w') as out_f:
        # Write header
        out_f.write("cell_barcode\tumi\tbarcode_umi\tread_name\tvb\tcls1\tcls2\tcls3\t"
                   "start_pos\tend_pos\ttotal_errors\tcls1_errors\tcls2_errors\tcls3_errors\t"
                   "linker1_errors\tlinker2_errors\torientation\thas_polyt\t"
                   "umi_start\tumi_quality\tumi_direction\tdetection_method\tsource_bam\n")
        
        with Pool(processes=workers, initializer=init_worker, initargs=(finder_data,)) as pool:
            for batch_res in pool.imap_unordered(process_batch, 
                                                  read_bam_batches(bam_file, batch_size),
                                                  chunksize=1):
                res, n_reads, n_bc = batch_res
                
                # Write results immediately and collect minimal stats
                for r in res:
                    # Write to file immediately
                    out_f.write(f"{r['cell_barcode']}\t{r['umi']}\t{r['barcode_umi']}\t{r['read_name']}\t{r['vb']}\t"
                               f"{r['cls1']}\t{r['cls2']}\t{r['cls3']}\t"
                               f"{r['start_pos']}\t{r['end_pos']}\t{r['total_errors']}\t"
                               f"{r['cls1_errors']}\t{r['cls2_errors']}\t{r['cls3_errors']}\t"
                               f"{r['linker1_errors']}\t{r['linker2_errors']}\t{r['orientation']}\t{r['has_polyt']}\t"
                               f"{r['umi_start']}\t{r['umi_quality']:.1f}\t{r['umi_direction']}\t"
                               f"{r['detection_method']}\t{source_name}\n")
                    
                    # Collect minimal statistics
                    cell_counts[r['cell_barcode']] += 1
                    stats['orientation'][r['orientation']] += 1
                    stats['vb'][r['vb']] += 1
                    stats['errors'][r['total_errors']] += 1
                    
                    if r['umi'] != 'N/A':
                        total_umis += 1
                        stats['umi_direction'][r['umi_direction']] += 1
                        # Sample UMI qualities to avoid memory bloat (keep every 100th)
                        if total_umis % 100 == 0:
                            stats['umi_qualities'].append(r['umi_quality'])
                    
                    # Sample positions (keep every 100th)
                    if total_barcodes % 100 == 0:
                        stats['positions'].append(r['start_pos'])
                    
                    if r['has_polyt']:
                        stats['polyt_count'] += 1
                    
                    total_barcodes += 1
                
                total_reads += n_reads
                
                # Progress every 100k reads
                if total_reads - last_reads >= 100000:
                    now = time.time()
                    elapsed = now - last_update
                    rate = (total_reads - last_reads) / elapsed if elapsed > 0 else 0
                    
                    pct = (total_barcodes / total_reads * 100) if total_reads > 0 else 0
                    umi_pct = (total_umis / total_barcodes * 100) if total_barcodes > 0 else 0
                    mem_mb = len(cell_counts) * 0.001  # Rough estimate
                    print(f"  {total_reads:,} reads, {total_barcodes:,} barcodes ({pct:.1f}%), "
                          f"UMIs: {total_umis:,} ({umi_pct:.1f}%), "
                          f"cells: {len(cell_counts):,} - {rate:.0f} reads/sec")
                    
                    last_update = now
                    last_reads = total_reads
    
    elapsed = time.time() - start
    rate = total_reads / elapsed if elapsed > 0 else 0
    
    print(f"\n✅ Done in {elapsed/60:.1f} min ({rate:.0f} reads/sec avg)")
    print(f"   Total reads: {total_reads:,}")
    print(f"   Barcodes found: {total_barcodes:,} ({total_barcodes/total_reads*100:.1f}%)")
    print(f"   Unique cells: {len(cell_counts):,}")
    print(f"   Results written to: {output_file}")
    
    return cell_counts, total_reads, total_barcodes, total_umis, stats


# write_results is no longer needed - streaming mode writes directly to disk


def print_stats_from_counters(cell_counts: Counter, total_reads: int, total_barcodes: int, 
                              total_umis: int, stats: Dict):
    """Print detailed statistics from pre-collected counters (memory efficient)"""
    print(f"\n{'='*70}")
    print("STATISTICS")
    print(f"{'='*70}")
    
    if total_barcodes == 0:
        print("No barcodes found!")
        return
    
    print(f"\nBasic counts:")
    print(f"  Total reads processed: {total_reads:,}")
    print(f"  Barcodes found: {total_barcodes:,} ({total_barcodes/total_reads*100:.1f}%)")
    print(f"  Unique cell barcodes: {len(cell_counts):,}")
    print(f"  Avg reads per cell: {total_barcodes/len(cell_counts):.1f}")
    
    # UMI statistics
    print(f"\n{'='*70}")
    print("UMI DETECTION")
    print(f"{'='*70}")
    print(f"  UMIs found: {total_umis:,} ({total_umis/total_barcodes*100:.1f}%)")
    
    if total_umis > 0:
        # Estimate unique barcode+UMI (can't compute exactly without full data)
        print(f"  (Duplication rate requires full data - see output file)")
        
        # UMI direction
        print(f"\n  UMI Position:")
        for direction, count in stats['umi_direction'].most_common():
            print(f"    {direction}: {count:,} ({count/total_umis*100:.1f}%)")
        
        # UMI quality (from sampled data)
        if stats['umi_qualities']:
            print(f"\n  UMI Quality (sampled):")
            print(f"    Mean:   {np.mean(stats['umi_qualities']):.1f}")
            print(f"    Median: {np.median(stats['umi_qualities']):.1f}")
            high_q = sum(1 for q in stats['umi_qualities'] if q >= 60)
            print(f"    High (≥60): {high_q/len(stats['umi_qualities'])*100:.1f}%")
    
    # Error distribution
    print(f"\n{'='*70}")
    print("BARCODE QUALITY")
    print(f"{'='*70}")
    print(f"\nCLS Error distribution:")
    for errors in sorted(stats['errors'].keys()):
        count = stats['errors'][errors]
        print(f"  {errors} errors: {count:,} ({count/total_barcodes*100:.1f}%)")
    
    # Orientation
    print(f"\nOrientation/Detection:")
    for orient, count in stats['orientation'].most_common():
        print(f"  {orient}: {count:,} ({count/total_barcodes*100:.1f}%)")
    
    # VB patterns
    print(f"\nVB pattern distribution:")
    for vb, count in stats['vb'].most_common():
        print(f"  {vb}: {count:,} ({count/total_barcodes*100:.1f}%)")
    
    # Barcode position (from sampled data)
    if stats['positions']:
        print(f"\nBarcode position (sampled):")
        print(f"  Mean: {np.mean(stats['positions']):.1f}")
        print(f"  Median: {np.median(stats['positions']):.1f}")
        print(f"  Range: {min(stats['positions'])} - {max(stats['positions'])}")
    
    # Poly-T presence
    print(f"\nPoly-T after barcode: {stats['polyt_count']:,} ({stats['polyt_count']/total_barcodes*100:.1f}%)")


def generate_knee_plot_from_counts(cell_counts: Counter, prefix: str):
    """Generate knee plot for cell calling using cell count data directly"""
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        
        print(f"\nGenerating knee plot...")
        
        sorted_counts = sorted(cell_counts.values(), reverse=True)
        
        if len(sorted_counts) < 10:
            print("Not enough cells for knee plot")
            return None, None
        
        ranks = range(1, len(sorted_counts) + 1)
        
        # Find knee point
        log_counts = np.log10([max(1, c) for c in sorted_counts])
        if len(log_counts) > 100:
            deriv = np.diff(log_counts)
            search_start = min(100, len(deriv) - 1)
            search_end = min(10000, len(deriv))
            if search_start < search_end:
                knee_idx = np.argmin(deriv[search_start:search_end]) + search_start
                knee_val = sorted_counts[knee_idx]
            else:
                knee_val = 10
        else:
            knee_val = 10
        
        # Create plot
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
        
        ax1.loglog(ranks, sorted_counts, 'b-', lw=1.5, alpha=0.8)
        ax1.axhline(y=knee_val, color='r', ls='--', lw=2, 
                   label=f'Knee threshold: {knee_val} reads')
        ax1.axhline(y=10, color='orange', ls=':', lw=2, 
                   label='Min 10 reads')
        ax1.set_xlabel('Cell Rank')
        ax1.set_ylabel('Reads per Cell')
        ax1.set_title('Knee Plot (Log-Log)')
        ax1.legend()
        ax1.grid(True, alpha=0.3)
        
        max_show = min(10000, len(sorted_counts))
        ax2.plot(range(1, max_show + 1), sorted_counts[:max_show], 'b-', lw=1.5, alpha=0.8)
        ax2.axhline(y=knee_val, color='r', ls='--', lw=2)
        ax2.axhline(y=10, color='orange', ls=':', lw=2)
        ax2.set_xlabel('Cell Rank')
        ax2.set_ylabel('Reads per Cell')
        ax2.set_title(f'Knee Plot (Top {max_show:,} Cells)')
        ax2.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        plot_file = f"{prefix}_knee.png"
        plt.savefig(plot_file, dpi=300, bbox_inches='tight')
        plt.close()
        
        cells_at_knee = sum(1 for c in sorted_counts if c >= knee_val)
        cells_at_10 = sum(1 for c in sorted_counts if c >= 10)
        
        print(f"✅ Knee plot saved: {plot_file}")
        print(f"\nCell calling estimates:")
        print(f"  Knee threshold ({knee_val} reads): {cells_at_knee:,} cells")
        print(f"  Min 10 reads: {cells_at_10:,} cells")
        
        # Save data
        data_file = f"{prefix}_knee_data.tsv"
        with open(data_file, 'w') as f:
            f.write("rank\tcell_barcode\tread_count\n")
            for rank, (cell, count) in enumerate(cell_counts.most_common(), 1):
                f.write(f"{rank}\t{cell}\t{count}\n")
        print(f"✅ Knee data saved: {data_file}")
        
        return knee_val, cells_at_knee
        
    except Exception as e:
        print(f"⚠️  Knee plot error: {e}")
        return None, None


def main():
    parser = argparse.ArgumentParser(
        description="BLAZING FAST Barcode & UMI Finder - LINKER-BASED VERSION (Memory Efficient)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic usage (recommended)
  python blazing_fast_linker.py input.bam cls_sets.pkl -o results.tsv

  # With more threads and knee plot
  python blazing_fast_linker.py input.bam cls_sets.pkl -o results.tsv -t 32 --knee-prefix sample1

  # Stricter matching
  python blazing_fast_linker.py input.bam cls_sets.pkl -o results.tsv --max-errors 0 --linker-errors 0
        """
    )
    
    parser.add_argument("bam_file", help="Input BAM file")
    parser.add_argument("cls_sets", help="CLS sets pickle file")
    parser.add_argument("-o", "--output", required=True, help="Output TSV file")
    parser.add_argument("-t", "--threads", type=int, default=32, 
                       help="Number of threads (default: 32)")
    parser.add_argument("--max-errors", type=int, default=1,
                       help="Max errors per CLS sequence (default: 1)")
    parser.add_argument("--linker-errors", type=int, default=1,
                       help="Max errors in linkers (default: 1)")
    parser.add_argument("--search-start", type=int, default=200,
                       help="Primary search region: first N bp (default: 200)")
    parser.add_argument("--search-end", type=int, default=2500,
                       help="Extended search up to N bp (default: 2500)")
    parser.add_argument("--batch-size", type=int, default=10000,
                       help="Batch size for processing (default: 10000)")
    parser.add_argument("--knee-prefix", 
                       help="Prefix for knee plot output files")
    parser.add_argument("--source-name",
                       help="Source BAM name for output (default: input filename)")
    
    args = parser.parse_args()
    
    # Determine source name
    if args.source_name:
        source_name = args.source_name
    else:
        import os
        source_name = os.path.basename(args.bam_file)
    
    print("="*70)
    print("BLAZING FAST BARCODE & UMI FINDER - LINKER-BASED VERSION")
    print("="*70)
    print(f"Input:  {args.bam_file}")
    print(f"Output: {args.output}")
    print(f"Workers: {args.threads}")
    print()
    print("LINKER-BASED DETECTION:")
    print("  ✓ Uses GTGA...GACA linker pairs (no BD primer required)")
    print("  ✓ Searches read start (0-200bp) and extended region")
    print("  ✓ NO reversed CLS searches (prevents duplicate cells)")
    print(f"  ✓ CLS matching: ≤{args.max_errors} errors per CLS")
    print(f"  ✓ Linker matching: ≤{args.linker_errors} errors")
    print("  ✓ STREAMING MODE: Low memory usage")
    print("="*70)
    
    # Initialize finder
    finder = LinkerBasedBarcodeFinder(
        args.cls_sets,
        max_err=args.max_errors,
        linker_err=args.linker_errors,
        search_start=args.search_start,
        search_end=args.search_end
    )
    
    # Process BAM with streaming writes
    cell_counts, total_reads, total_barcodes, total_umis, stats = process_parallel_streaming(
        args.bam_file, finder, args.threads, args.batch_size, source_name, args.output
    )
    
    if total_barcodes == 0:
        print("\n❌ No barcodes found!")
        print("   Try: --max-errors 2 or --linker-errors 2")
        return
    
    # Print statistics
    print_stats_from_counters(cell_counts, total_reads, total_barcodes, total_umis, stats)
    
    # Generate knee plot if requested
    if args.knee_prefix:
        generate_knee_plot_from_counts(cell_counts, args.knee_prefix)
    
    # Final assessment
    unique_cells = len(cell_counts)
    
    print(f"\n{'='*70}")
    print("FINAL ASSESSMENT")
    print(f"{'='*70}")
    
    if 2000 <= unique_cells <= 8000:
        print(f"🎉 EXCELLENT! {unique_cells:,} cells - in expected range")
    elif unique_cells < 2000:
        print(f"⚠️  Low cell count: {unique_cells:,}")
        print("   Try: --max-errors 2 or --linker-errors 2")
    else:
        print(f"⚠️  High cell count: {unique_cells:,}")
        print("   Check knee plot and apply filtering")
    
    print(f"\n{'='*70}")
    print("✅ COMPLETE")
    print(f"{'='*70}")


if __name__ == "__main__":
    main()
