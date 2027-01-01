# Getting started

## Examples

FNFT comes with several examples, both in C and MATLAB, which are
located in the 'examples' directory. For example, run the following
commands in a terminal (adapt the paths to your system).

    cd ~/FNFT/examples/
    ./fnft_nsev_example
    ./fnft_nsep_example
    ./fnft_kdvv_example
    ./fnft_kdvp_example
    ./fnft_manakovv_example
    ./fnft_kdvv_inverse_example
    ./fnft_nsev_inverse_example

The sources for the examples can be found in the same directory. The
example binaries have already been built together with the library. If
you want to see the exact commands that were used to compile the
examples, add `--verbose` to the build command as shown below.

    cmake --build . --parallel 4 --verbose

If the MATLAB interface has been built, try the following in MATLAB
(adapt the paths to your system):

    addpath ~/FNFT/matlab/
    mex_fnft_version
    cd ~/FNFT/examples
    mex_fnft_kdvv_example_1
    mex_fnft_kdvp_example_1
    mex_fnft_nsev_example_1
    mex_fnft_nsep_example_1
    mex_fnft_manakovv_example_1
    mex_fnft_kdvv_inverse_example_1
    mex_fnft_nsev_inverse_example_1

More examples can be found in the same folder.
    
The same commands should work with GNU Octave. Note that for use with
Octave, the mex interface must be built manually (see INSTALL.md).
    
## Documentation

The documentation of the C interface is available online at

[https://fastnft.github.io/FNFT/](https://fastnft.github.io/FNFT/)

The C interface is separated into a public part ('fnft_' prefix) and a
private part ('fnft__' prefix). The public part corresponds to the header
files directly inside the 'include' folder. The header files in the
subdirectories of the 'include' folder are considered private. To build
the documentation yourself, run doxygen in the main folder of the library.
It can then be found in the doc folder. Simply open the file
'~/FNFT/doc/html/index.html' in your web browser.

The MATLAB/GNU Octave interface is documented in the usual way. Run the commands

    help mex_fnft_version
    help mex_fnft_kdvv
    help mex_fnft_kdvp
    help mex_fnft_nsev
    help mex_fnft_nsep
    help mex_fnft_manakovv
    help mex_fnft_kdvv_inverse
    help mex_fnft_nsev_inverse

in MATLAB or Octave to get more information.
