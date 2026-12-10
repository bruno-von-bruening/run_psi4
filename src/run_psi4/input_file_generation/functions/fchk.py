def write_fchk(wfn, filename):
    """Write a formatted checkpoint with Psi4's standard density labels."""
    import re

    import psi4

    # Psi4 can warn about equal labels because it compares string identity.
    print_out = psi4.core.print_out
    same_label_warning = re.compile(
        r"FCHKWriter: !WARNING! method '([^']+)''? renamed to label '\1'\.\s*"
    )

    def print_fchk_message(message):
        if same_label_warning.fullmatch(message) is None:
            print_out(message)

    # Apply the filter only while Psi4 writes this checkpoint.
    psi4.core.print_out = print_fchk_message
    try:
        psi4.fchk(wfn, filename)
    finally:
        psi4.core.print_out = print_out
