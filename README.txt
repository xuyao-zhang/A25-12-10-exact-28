A(25,12,10) = 28
================

Author: Xuyao Zhang
Date:   2026-12-06 (version 1)

Result
------
A(25,12,10) is the maximum number of binary words of length 25 and weight 10 with
pairwise Hamming distance at least 12. This archive contains a proof that

    A(25,12,10) = 28.

A. E. Brouwer's table "Bounds for binary constant weight codes"
(https://aeb.win.tue.nl/codes/Andw.html, consulted 2026-12-06) lists 28-36 for this
entry and attributes the upper bound 36 to H. K. Kim and P. T. Toan, "Improved
Semidefinite Programming Bound on Sizes of Codes", IEEE Trans. Inform. Theory 59(11)
(2013) 7337-7345, arXiv:1212.3467. The lower bound 28 is the known code of that table.
The new part is the upper bound 28.

Structure of the proof:
  * A(25,12,10) <= 30 follows from a short rank argument without any computation
    (appendix, section I).
  * 30 words are excluded by a small exact computation (appendix, section II).
  * 29 words are excluded by an exhaustive finite computation (sections 2-6 and
    appendix, section III). The scan of the eight-word bases and the ninth-word test
    are each carried out by two separately written programs. These share the
    mathematical reduction, the classification of five-word components and the table
    of four-component projection supports written by src/prep8.py.

The proof is computer-assisted and has not yet been externally peer reviewed.

Files
-----
proof_en.html      the proof, English translation
proof_zh.html      the proof, Chinese original
verify_exact.py    replays the complete calculation
data/code28.txt    the 28 codewords, one 25-bit binary string per line
data/graph8.g6     the 12346 simple graphs on 8 vertices (third-party data, see below)
src/               sources of all checks
evidence/          log of a complete replay, both first-stage lists, the 191 terminal records
SHA256SUMS.txt     SHA-256 of every other file; check with: sha256sum -c SHA256SUMS.txt

src/verify_upper29.py performs the exclusion of 30 words (appendix, section II), the
exclusion of six-word components and the case of five five-word components plus four
further words; src/verify_seven.py treats the cases with seven-word components.
src/prep8.py encodes four-component projector supports. src/scan8.cpp and
src/restore.cpp perform fraction-free elimination and the ninth-word test. src/simple8.cpp
generates an independent simple graph catalogue, src/modscan.cpp uses finite-field linear
algebra, and src/check_last.py compares the candidate sets and completes a separate
ninth-word test.

Replay
------
Extract the full archive and run from a terminal, inside the extracted folder:

    python verify_exact.py          (python3 on systems where that is the command name)

Requirements: Python 3.10 or newer, NumPy, and a C++20 compiler (g++, clang++, or MSVC).
The runner compiles the local sources and writes temporary and derived files to work/.
It needs no online database, no SAT solver, and no credentials.
The replay recomputes everything, compares its three result lists with the copies in
evidence/, and must end with the line

    VERIFIED: A(25,12,10) = 28

Running time is about one minute on a current desktop PC.

Tested configuration: Windows 11, MSVC 19.44 (x64), Python 3.12.10, NumPy 2.5.4;
evidence/run.log is the log of that run (line endings normalised to LF, as in the result
lists). The runner also supports g++ and clang++; the C++ sources pass a syntax-only
check with clang 17 and libc++ (Android NDK, Linux target), but a complete run on Linux
or macOS has not been made by the author.

Licence and credits
-------------------
The proof texts, programs, logs and result lists in this archive are released by the
author under the Creative Commons Attribution 4.0 International licence (CC BY 4.0),
https://creativecommons.org/licenses/by/4.0/

The two files in data/ are not original to this work. They are included with attribution
so that the replay runs offline, and are not covered by the licence above:

  * data/code28.txt is the known 28-word code. It was expanded by the author from the
    cyclic representatives published in A. E. Brouwer's constant-weight code table:
    https://aeb.win.tue.nl/codes/cwc/d12/i25.10
  * data/graph8.g6 is an unmodified copy of
    https://users.cecs.anu.edu.au/~bdm/data/graph8.g6
    from Brendan McKay's collection "Combinatorial Data",
    https://users.cecs.anu.edu.au/~bdm/data/graphs.html
    It can be replaced by a fresh download (its SHA-256 is in SHA256SUMS.txt). The
    second scan does not use this file: src/simple8.cpp generates its own catalogue.

Acknowledgement: AI language models were used in developing the proof, in writing the
programs, and in preparing and translating the texts. The author takes full
responsibility for the content.
