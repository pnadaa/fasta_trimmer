import argparse


def check_positive_float(value):
    """
    This function checks if the argparse input is a positive float for percentage argument
    """
    try:
        value = float(value)
        if value <= 0 or value >= 100:
            raise argparse.ArgumentTypeError(f"{value} must be between 0 and 100 (exclusive)")
    except ValueError:
        raise Exception(f"{value} is not a valid number")
    return value


def check_type(value):
    """
    This function checks if the argparse input is valid for the type argument
    """
    try:
        value = int(value)
        if value <= 0 or value > 4:
            raise argparse.ArgumentTypeError(f"{value} is not a valid option")
    except ValueError:
        raise Exception(f"{value} is not a positive integer")
    return value


def load_fasta(input_file):
    """
    Loads the fasta file and returns a list of [header, sequence] pairs.
    Handles multi-line sequences properly.
    """
    sequences = []
    current_header = None
    current_sequence = []
    
    with open(input_file, "r", encoding="utf-8") as file:
        for line in file:
            line = line.strip()
            if line.startswith(">"):
                # Save the previous sequence if it exists
                if current_header is not None:
                    sequences.append([current_header, "".join(current_sequence)])
                # Start a new sequence
                current_header = line[1:]  # Remove the ">"
                current_sequence = []
            else:
                # Accumulate sequence lines
                current_sequence.append(line)
        
        # Don't forget the last sequence
        if current_header is not None:
            sequences.append([current_header, "".join(current_sequence)])
    
    return sequences


def process_sequences(sequences, percent_5prime, percent_3prime):
    """
    Transforms the sequences into an array with trimmed sequences based on percentage.
    """
    sequence_array = []
    
    for seq_name, full_sequence in sequences:
        # Calculate how many bases to trim from each end based on percentage
        seq_len = len(full_sequence)
        trim_5prime = int(seq_len * (percent_5prime / 100.0))
        trim_3prime = int(seq_len * (percent_3prime / 100.0))
        
        # Handle edge case where trimming exceeds sequence length
        if trim_5prime + trim_3prime >= seq_len:
            five_prime_trimmed = ""
            three_prime_trimmed = ""
            both_trimmed = ""
        else:
            # Trim from 5' end (start)
            five_prime_trimmed = full_sequence[trim_5prime:]
            
            # Trim from 3' end (end)
            if trim_3prime > 0:
                three_prime_trimmed = full_sequence[:-trim_3prime]
            else:
                three_prime_trimmed = full_sequence
            
            # Trim from both ends
            if trim_3prime > 0:
                both_trimmed = full_sequence[trim_5prime:-trim_3prime]
            else:
                both_trimmed = full_sequence[trim_5prime:]
        
        # Save the sequence name and associated processed sequences into an array for output
        mini_sequence_array = [seq_name, full_sequence, five_prime_trimmed, 
                               three_prime_trimmed, both_trimmed]
        sequence_array.append(mini_sequence_array)
    
    return sequence_array


def format_output_name(args):
    """
    Formatting the output name based on the args or based on the type of processing
    """
    if args.output is None:
        if args.type == 1:
            output_file = f"fullSequence_{args.input}"
        elif args.type == 2:
            output_file = f"5prime_trimmed_{args.input}"
        elif args.type == 3:
            output_file = f"3prime_trimmed_{args.input}"
        elif args.type == 4:
            output_file = f"both_trimmed_{args.input}"
    else:
        output_file = str(args.output)
    
    return output_file


def write_output(output_file, sequence_array, output_type):
    """
    Writes any content parsed into the file.
    """
    with open(output_file, "w", encoding="utf-8") as file:
        for sequences in sequence_array:
            seq_name = sequences[0]
            
            if output_type == 1:
                file.write(f">fullseq_{seq_name}\n")
                file.write(f"{sequences[1]}\n")
            elif output_type == 2:
                file.write(f">5_prime_trimmed_{seq_name}\n")
                file.write(f"{sequences[2]}\n")
            elif output_type == 3:
                file.write(f">3_prime_trimmed_{seq_name}\n")
                file.write(f"{sequences[3]}\n")
            elif output_type == 4:
                file.write(f">both_trimmed_{seq_name}\n")
                file.write(f"{sequences[4]}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        prog='Percentage Trimmer',
        description='This program trims a percentage from the 5\' and/or 3\' ends of sequences in a fasta file',
        epilog='Thank you for using! -Chris')
    
    parser.add_argument("-t", "--type", required=True, type=check_type, 
                        help="The type of output file: 1: full sequence (same as input), 2: 5' end trimmed, 3: 3' end trimmed, 4: both ends trimmed.")
    
    parser.add_argument("-i", "--input", required=True, 
                        help="Name of the input filename")
    
    parser.add_argument("-o", "--output", required=False, default=None,
                        help="What would you like the output file to be named? Default: auto-generated based on type")
    
    parser.add_argument("-p5", "--percent_5prime", type=check_positive_float, required=False, default=10.0,
                        help="The percentage to trim from the 5' end. Default = 10.0")
    
    parser.add_argument("-p3", "--percent_3prime", type=check_positive_float, required=False, default=10.0,
                        help="The percentage to trim from the 3' end. Default = 10.0")
    
    parser.add_argument("-p", "--percent", type=check_positive_float, required=False,
                        help="The percentage to trim from both ends (overrides -p5 and -p3 if specified)")
    
    args = parser.parse_args()
    
    # If --percent is specified, use it for both ends
    if args.percent is not None:
        percent_5prime = args.percent
        percent_3prime = args.percent
    else:
        percent_5prime = args.percent_5prime
        percent_3prime = args.percent_3prime
    
    # Load fasta file
    sequences = load_fasta(args.input)
    
    # Process sequences with percentage trimming
    sequence_array = process_sequences(sequences, percent_5prime, percent_3prime)
    
    # Format output filename
    output_file = format_output_name(args)
    
    # Write output
    write_output(output_file, sequence_array, args.type)
    
    print(f"Processing complete! Output written to: {output_file}")
    print(f"Processed {len(sequence_array)} sequences")
