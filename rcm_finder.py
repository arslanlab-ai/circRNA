# -*- coding: utf-8 -*-
"""
Created on Thu Jan 23 12:09:08 2025

@author: umutc
"""

from tqdm import tqdm

def calculate_gc_content(sequence):
    """Calculate the GC content of a sequence."""
    gc_count = sequence.count("G") + sequence.count("C")
    return (gc_count / len(sequence)) * 100 if sequence else 0

def find_base_pairing_regions(seq1, seq2, min_length=20, max_gaps=1, gap_size=1, max_alignments=None, is_rna=True): 
    """
    Find regions of base pairing between two RNA/DNA sequences.

    Args:
        seq1 (str): First sequence.
        seq2 (str): Second sequence.
        min_length (int): Minimum length of a pairing region.
        max_gaps (int): Maximum number of gaps allowed in an alignment.
        gap_size (int): Maximum size of a single allowed gap.
        max_alignments (int): Maximum number of alignments to return for display.
        is_rna (bool): Whether the sequences are RNA (if False, assumes DNA).

    Returns:
        list: List of tuples containing aligned regions and their positions, sorted by pairing count and GC content.
    """
    if is_rna:
        pairing = {"A": "U", "U": "A", "G": "C", "C": "G"}
    else:
        pairing = {"A": "T", "T": "A", "G": "C", "C": "G"}

    results = []
    len1, len2 = len(seq1), len(seq2)

    total_iterations = len1 * len2
    progress_bar = tqdm(total=total_iterations, desc="Processing alignments", unit="alignment")

    for start1 in range(len1):
        for start2 in range(len2):
            aligned1, aligned2, pairing_map = [], [], []
            gaps_used = 0
            current_gap_length = 0
            pairing_count = 0

            i, j = start1, start2
            started = False
            while i < len1 and j < len2:
                if seq2[j] == pairing.get(seq1[i], None):
                    if current_gap_length > 0:
                        if gaps_used >= max_gaps:
                            break
                        gaps_used += 1
                        current_gap_length = 0

                    aligned1.append(seq1[i])
                    aligned2.append(seq2[j])
                    pairing_map.append("|")
                    pairing_count += 1
                    started = True
                else:
                    if started and current_gap_length < gap_size:
                        aligned1.append(seq1[i])
                        aligned2.append(seq2[j])
                        pairing_map.append(" ")
                        current_gap_length += 1
                    else:
                        break

                i += 1
                j += 1

            while aligned1 and (aligned1[0] not in pairing or seq2[start2] != pairing.get(seq1[start1], None)):
                aligned1.pop(0)
                aligned2.pop(0)
                pairing_map.pop(0)
                start1 += 1
                start2 += 1

            while aligned1 and (aligned1[-1] not in pairing or seq2[j-1] != pairing.get(seq1[i-1], None)):
                aligned1.pop()
                aligned2.pop()
                pairing_map.pop()
                i -= 1
                j -= 1

            total_length = i - start1

            if total_length >= min_length:
                gc_content = calculate_gc_content(aligned1)
                results.append((pairing_count, start1, start2, gc_content, "".join(aligned1), "".join(pairing_map), "".join(aligned2)))

            progress_bar.update(1)

    progress_bar.close()

    # Sort primarily by pairing_count, then by GC content, both in descending order
    results.sort(key=lambda x: (x[0], x[3]), reverse=True)

    return results

def save_results_to_file(results, file_name):
    """Save alignment results to a text file."""
    with open(file_name, "w") as file:
        for idx, (pairing_count, matching_percentage, start1, start2, gc_content, aligned1, pairing_map, aligned2) in enumerate(results, 1):
            alignment_info = (f"Alignment {idx} (start1={start1}, start2={start2}, pairing_count={pairing_count}, "
                              f"Matching %={matching_percentage:.2f}%, GC Content={gc_content:.2f}%):\n"
                              f"{aligned1}\n{pairing_map}\n{aligned2}\n\n")
            file.write(alignment_info)
    print(f"Results saved to {file_name}")


def main():
    print("Sequence Base Pairing Finder")
    seq1 = input("Enter the first sequence: ").upper()
    seq2 = input("Enter the second sequence: ").upper()
    sequence_type = input("Is this RNA or DNA? (Enter 'RNA' or 'DNA'): ").strip().upper()

    is_rna = sequence_type == 'RNA'

    min_length = int(input("Enter the minimum length of alignments to consider: "))
    max_gaps = int(input("Enter the maximum number of gaps allowed: "))
    gap_size = int(input("Enter the maximum size of a single gap allowed: "))
    max_alignments_display = int(input("Enter the maximum number of alignments to display: "))
    
    min_pairing_count = int(input("Enter the minimum number of matches required: "))  # Threshold for minimum matches
    min_match_percentage = float(input("Enter the minimum matching percentage required: "))  # New threshold for match percentage

    results = find_base_pairing_regions(seq1, seq2, min_length, max_gaps, gap_size, None, is_rna)

    # Calculate matching percentage and filter results based on thresholds
    filtered_results = []
    for res in results:
        pairing_count, start1, start2, gc_content, aligned1, pairing_map, aligned2 = res
        total_alignment_length = len(aligned1)  # Total length of the matched sequence
        matching_percentage = (pairing_count / total_alignment_length) * 100 if total_alignment_length > 0 else 0

        if pairing_count >= min_pairing_count and matching_percentage >= min_match_percentage:
            filtered_results.append((pairing_count, matching_percentage, start1, start2, gc_content, aligned1, pairing_map, aligned2))

    # Sort results first by pairing count, then by matching percentage (both descending)
    filtered_results.sort(key=lambda x: (x[0], x[1]), reverse=True)

    if not filtered_results:
        print("No alignments found that meet the criteria.")
    else:
        print("\nAlignments:")
        for idx, (pairing_count, matching_percentage, start1, start2, gc_content, aligned1, pairing_map, aligned2) in enumerate(filtered_results[:max_alignments_display], 1):
            alignment_info = (f"Alignment {idx} (start1={start1}, start2={start2}, pairing_count={pairing_count}, "
                              f"Matching %={matching_percentage:.2f}%, GC Content={gc_content:.2f}%):\n"
                              f"{aligned1}\n{pairing_map}\n{aligned2}\n")
            print(alignment_info)

        save_option = input("Do you want to save the results to a file? (yes/no): ").strip().lower()
        if save_option == 'yes':
            file_name = input("Enter the file name (with .txt extension): ").strip()
            save_results_to_file(filtered_results, file_name)

    print(f"\nTotal alignments meeting the criteria: {len(filtered_results)}")

if __name__ == "__main__":
    main()

