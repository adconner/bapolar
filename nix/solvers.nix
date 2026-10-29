{ pkgs }:

let
  # `pkgs.scip` is an unrelated code-indexing tool.
  scip = pkgs.scipopt-scip;
in
{
  inherit scip;
  inherit (pkgs) frobby;

  # PySCIPOpt is not yet packaged in the pinned nixpkgs. Build against the
  # same SCIP used by the command-line solver and Sage's Python interpreter.
  pyscipopt = pkgs.python3Packages.buildPythonPackage (finalAttrs: {
    pname = "pyscipopt";
    version = "6.3.0";
    pyproject = true;

    src = pkgs.fetchFromGitHub {
      owner = "scipopt";
      repo = "PySCIPOpt";
      tag = "v${finalAttrs.version}";
      hash = "sha256-MpKyqZRQrXBEKqIMn0lrwWqFJj2M1smIxkHsp2YcAuo=";
    };

    build-system = with pkgs.python3Packages; [
      setuptools
      cython
      numpy
    ];
    buildInputs = [ scip ];
    dependencies = [ pkgs.python3Packages.numpy ];
    env.SCIPOPTDIR = "${scip}";

    nativeCheckInputs = with pkgs.python3Packages; [
      pytestCheckHook
      networkx
    ];
    pythonImportsCheck = [ "pyscipopt" ];

    meta = {
      description = "Python interface to the SCIP optimization suite";
      homepage = "https://github.com/scipopt/PySCIPOpt";
      license = pkgs.lib.licenses.mit;
    };
  });
}
