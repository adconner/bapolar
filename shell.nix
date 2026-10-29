let
  pkgs = import (fetchTarball "https://github.com/NixOS/nixpkgs/tarball/9ca440cd0acccda37e3e00120918e1165028ff36") { config = {}; overlays = []; };
  # current pweave broken, use this one
  pweavepkgs = import (fetchTarball "https://github.com/NixOS/nixpkgs/tarball/dd468156849bd7da0c93eec88d89cd5a7ea842b1") { config = {}; overlays = []; };

  papilo = pkgs.stdenv.mkDerivation {
    pname = "papilo";
    version = "2.2.0";
    src = pkgs.fetchFromGitHub {
      owner = "scipopt";
      repo = "papilo";
      rev = "v2.2.0";
      hash = "sha256-X6xr7nhTj5q8QJHn4AtUZSTyVusUDv5X4Dgv0bLf0kE=";
    };
    nativeBuildInputs = with pkgs; [
      cmake
      gfortran
    ];
    buildInputs = with pkgs; [
      boost
      tbb
      gmp
      blas
      lapack
    ];
  };
  soplex = pkgs.stdenv.mkDerivation {
    pname = "soplex";
    version = "7.1.6";
    src = pkgs.fetchFromGitHub {
      owner = "scipopt";
      repo = "soplex";
      rev = "release-716";
      hash = "sha256-v2lDtnY3O1nP8RYALqpeO8q4b3bUAKZe4b3QhtnGiGg=";
    };
    nativeBuildInputs = with pkgs; [
      cmake
    ];
    buildInputs = with pkgs; [
      gmp
      boost
      tbb
      blas
      lapack
      zlib
      mpfr
      ];
  };
  scip = pkgs.stdenv.mkDerivation {
    pname = "scip";
    version = "9.2.4";
    src = pkgs.fetchFromGitHub {
      owner = "scipopt";
      repo = "scip";
      rev = "v924";
      hash = "sha256-nwFRtP63/HPfk9JhcyLKApicgqE9IF+7s5MGGrVJrpM=";
    };

    cmakeFlags = [ "-DZIMPL=off" ];
    nativeBuildInputs = with pkgs; [
      cmake
      wget
      unzip
      git
      pkg-config
      flex
      bison
      gfortran
      file
    ];
    buildInputs = with pkgs; [
      gmp
      gnum4
      xz
      zlib
      readline
      boost
      tbb
      blas
      lapack
      gsl
      cliquer
      metis
      ipopt
      mpfr
      soplex
      papilo
      ];
  };
  pyscipopt = pkgs.python3Packages.buildPythonPackage {
        pname = "PySCIPOpt";
        version = "v5.6.0";
        src = pkgs.fetchFromGitHub {
          owner = "scipopt";
          repo = "PySCIPOpt";
          rev = "v5.6.0";
          hash = "sha256-e10rIeiFlMaTWm48mHfKgxpgjCKGrl670z1SI2frWEA=";
        };
        buildInputs = with pkgs; [
          python3Packages.cython
          scip
        ];
        propagatedBuildInputs = [ pkgs.python3Packages.numpy ];
        SCIPOPTDIR = "${scip}";
        pyproject = true;
        build-system = [ pkgs.python3Packages.setuptools ];
      };

  frobby = pkgs.stdenv.mkDerivation {
        pname = "frobby";
        version = "0.9.5";
        src = pkgs.fetchFromGitHub {
          owner = "Macaulay2";
          repo = "frobby";
          rev = "v0.9.5";
          hash = "sha256-wa1lCqQyctS3hgs84S28aRpU9UCciI0WU9oEjAzhg44=";
        };
        makeFlags = [ "PREFIX=${placeholder "out"}" "BIN_INSTALL_DIR=${placeholder "out"}/bin" ];
        postPatch = "substituteInPlace Makefile --replace '@/usr/bin/env' '@env'";
        buildInputs = with pkgs; [
          gmp
        ];
      };

in
  pkgs.mkShell {
    buildInputs = with pkgs; [
      sage
      pweavepkgs.python3Packages.pweave

      z3
      python3Packages.z3-solver

      frobby
      scip
      pyscipopt
    ];
}
