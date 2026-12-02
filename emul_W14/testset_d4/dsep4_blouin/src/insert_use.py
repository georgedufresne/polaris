import re

def is_continuation_line(line):
    """Check if a line is a continuation in Fortran77."""
    return len(line) > 5 and line[5] not in (' ', '0')

def get_subroutine_declaration(lines, start_index):
    """Extract a full subroutine declaration that may span multiple lines."""
    declaration = ''
    i = start_index
    while i < len(lines):
        line = lines[i]
        stripped = line.rstrip('\n')
        declaration += stripped
        if not is_continuation_line(stripped):
            break
        i += 1
    return declaration, i

def should_delete_line(line, delete_start):
    """Check if a line (excluding trailing whitespace) starts with the delete pattern."""
    return line.lstrip().startswith(delete_start)

def delete_with_continuations(lines, delete_start):
    """Delete lines and continuation lines that start with the given pattern."""
    result = []
    skip = False
    for i in range(len(lines)):
        if skip:
            if is_continuation_line(lines[i]):
                continue
            else:
                skip = False  # end of continuation block

        if should_delete_line(lines[i], delete_start):
            skip = True  # mark this and any following continuation lines for deletion
            continue
        result.append(lines[i])
    return result

def process_file(filename, comment, delete_start):
    with open(filename, 'r') as file:
        lines = file.readlines()

# First delete specified lines and continuations
    lines = delete_with_continuations(lines, delete_start)

# now add the use statement after subroutine declaration

    modified_lines = []
    i = 0
    while i < len(lines):
        line = lines[i]
        # Check if this is the start of a subroutine declaration
        if re.match(r'^\s*SUBROUTINE', line, re.IGNORECASE):
            start_index = i
            declaration, end_index = get_subroutine_declaration(lines, i+1)
            modified_lines.extend(lines[start_index:end_index])
            # Add the comment line
            modified_lines.append(f"       {comment}\n")
            i = end_index 
        else:
            modified_lines.append(line)
            i += 1

    with open(filename, 'w') as file:
        file.writelines(modified_lines)
    print(f"Updated {filename}")

def main():
    file_list_path = input("Enter the path to the file containing Fortran77 filenames: ").strip()
    comment = input("Enter the comment to add after each subroutine declaration: ")
    delete_start = input("Enter the string that marks lines to delete (ignores leading spaces): ").strip()

    print("main: delete_start:", delete_start)

    try:
        with open(file_list_path, 'r') as f:
            filenames = [line.strip() for line in f if line.strip()]
    except FileNotFoundError:
        print(f"Error: File '{file_list_path}' not found.")
        return

    for filename in filenames:
        process_file(filename, comment, delete_start)

if __name__ == '__main__':
    main()

