# Installation

## Required tools

The following tools are needed in order to build FNFT:

* [CMake](https://cmake.org/), minimum version 3.17.3.
* A C compiler.
* A Fortran compiler.

For the MATLAB interface, additionally the following is needed:

* A C++ compiler.
* [MATLAB](https://www.mathworks.com/products/matlab.html).

We use the [GNU compiler collection](https://gcc.gnu.org/) to build FNFT. The documentation is built with [Doxygen](www.doxygen.org).

## Building under Linux

FNFT is mostly developed under Linux. We describe the build process for
a fresh installation of [Ubuntu 16.04 Desktop](https://www.ubuntu.com/download/desktop).
First, install the missing tools by running the command

    sudo apt install git cmake gfortran doxygen

in a terminal. Then, extract the source code of FNFT into a directory and change into that directory. To install (for example) in `~/FNFT`, run the commands

    cd ~
    git clone https://github.com/FastNFT/FNFT.git

We are now ready to build FNFT:

    cd ~/FNFT/
    mkdir build
    cd build
    cmake ..
    cmake --build . --parallel 4

To test that everything works as expected, run the command

    ctest --output-on-failure -j4

If MATLAB is installed, the MATLAB interface should have been built
automatically. It can be found in the `matlab` folder.

To use the Matlab interface with GNU Octave instead, start Octave and run the commands

    cd ~/FNFT/matlab
    build_with_octave

### System-wide installation

To make FNFT available for all users of the system, run the commands

    cd ~/FNFT/build
    sudo cmake --install .
    sudo ldconfig

To uninstall FNFT, run the commands

    cd ~/FNFT/build
    sudo xargs rm < install_manifest.txt

### Customization

* FNFT can make use of the [FFTW ("Fastest Fourier Transform in the West")](http://www.fftw.org) library if available. This can result in a noticeable speed up. In order to activate FFTW, pass the parameter `-DENABLE_FFTW=ON` to cmake.
* FNFT enables machine-specific optimizations by default. These have occasionally caused tests to fail in the past. Pass the parameter `-DMACHINE_SPECIFIC_OPTIMIZATION=OFF` to cmake to turn them off.
* Pass `-DDEBUG=ON` to cmake to enable debugging symbols and diagnostic output. For interactive debugging, also pass `-DOPTIMIZE_FOR_DEBUGGING=ON` to use `-Og` with GCC and GFortran and disable the GCC `-Ofast` pragma for polynomial multiplication. Both options are independent and off by default.
* During a system-wide installation, FNFT is by default installed in `/usr/local` on Unix-like systems. To change this directory, e.g., to `/usr`, pass the parameter `-DCMAKE_INSTALL_PREFIX=/usr` to cmake.
* To avoid building the MATLAB interface, pass the parameter `-DWITH_MATLAB=OFF` to cmake.
* To avoid building the tests, pass the parameter `-DBUILD_TESTS=OFF` to cmake.

## Building under Windows

The following instructions have been tested under Windows 7/8/10. A simple way to build FNFT is via the [Scoop](http://scoop.sh/) packet manager. Make sure that [PowerShell 3](https://docs.microsoft.com/en-us/powershell/scripting/setup/installing-windows-powershell?view=powershell-6) is available. (We recommend _not_ to run the 32 bit version "PowerShell (x86)" on a 64 bit machine unless there are specific reasons for it.) Run the command

    powershell.exe -ExecutionPolicy RemoteSigned

in the PowerShell to change the execution policy for the current Powershell session to allow installation of Scoop (Read more about [execution policies](https://docs.microsoft.com/en-us/powershell/module/microsoft.powershell.core/about/about_execution_policies?view=powershell-6)). Run the command

    iex (new-object net.webclient).downloadstring('https://get.scoop.sh')

in the PowerShell to install Scoop. Then, run the commands

    scoop install git
    scoop install cmake
    scoop install mingw

in the PowerShell to install the required tools. Change (for example) to your home directory,
download FNFT, and change into the new dir:

    git clone https://github.com/FastNFT/FNFT.git
    cd FNFT

Create a build directory and run cmake there

    mkdir build
    cd build
    cmake .. -G"MinGW Makefiles"

Build the library:

    cmake --build . --parallel 4

Run the tests:

    ctest --output-on-failure -j4

_Note:_ If MATLAB is installed, the MATLAB interface should have been built automatically. It can be found in the 'matlab' folder. Please copy the libfnft... dll file and the mex_... mexw... files manually from the 'build' into the 'matlab' folder.

To use the Matlab interface with GNU Octave instead, start Octave, change into the matlab folder and run the command

    build_with_octave

(For our tests, we installed Octave using the Scoop package manager.)

## Building under MacOS

The following instructions have been tested under MacOS 10.12 (Sierra). The
simplest way to build FNFT is with the help of the [Homebrew](https://brew.sh) package manager. To install it, open a terminal and enter the command

    /usr/bin/ruby -e "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/master/install)"

Then, run the commands

    brew install cmake
    brew install gcc@7

Now, download the library in (for example) your home directory by running the command

    cd ~
    git clone https://github.com/FastNFT/FNFT.git

in the terminal. Finally, change into the directory and build using the commands

    cd FNFT
    mkdir build
    cd build
    CC=gcc-7 FC=gfortran-7 cmake ..
    cmake --build . --parallel 4

To test if the build was successful, run the command

    ctest --output-on-failure -j4

### System-wide installation and customization

Please read the instructions for Linux systems above.
