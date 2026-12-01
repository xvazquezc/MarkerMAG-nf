"""The folder for large working files (-tmp_dir).

The large working files of link and get_cp_num (link's FASTA copies of the
reads, read subsets, samtools sort's temporary files) go to one folder. By
default it is "tmp" in the working directory; on a cluster it can be
node-local disk (e.g. $PBS_JOBFS), which doesn't count towards the shared
filesystem's quotas. MarkerMAG-nf gives the same folder to every tool.
"""

import os


def working_tmp_dir(tmp_dir, working_directory):
    """The folder to use (created): tmp_dir, or working_directory/tmp."""
    folder = os.path.abspath(tmp_dir or os.path.join(working_directory, 'tmp'))
    os.makedirs(folder, exist_ok=True)
    return folder


def sort_tmp_prefix(tmp_dir, output_file):
    """samtools sort -T prefix for output_file's temporary files."""
    return os.path.join(tmp_dir, '%s.sort_tmp' % os.path.basename(output_file))


def remove_if_empty(folder):
    """Remove folder if it is empty (the default tmp folder, when done)."""
    try:
        os.rmdir(folder)
    except OSError:
        pass
