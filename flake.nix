{
  description = "Weak border apolarity: SageMath development and audit environment";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
  };

  outputs =
    {
      self,
      nixpkgs,
    }:
    let
      system = "x86_64-linux";
      pkgs = import nixpkgs { inherit system; };
      solvers = import ./nix/solvers.nix { inherit pkgs; };

      sage = pkgs.sage.override {
        # Adding Python packages changes only the Sage environment, not sagelib.
        # Run this project's checks instead of repeating Sage's full test suite.
        requireSageTests = false;
        extraPythonPackages = ps: [
          solvers.pyscipopt
          ps.z3-solver
        ];
      };

      runtimeTools = [
        sage
        solvers.scip
        solvers.frobby
        pkgs.z3
        pkgs.gnumake
        pkgs.stdenv.cc
        pkgs.pkg-config
      ];

      prepareCheck = ''
        export DOT_SAGE="$TMPDIR/bapolar-sage"
        export MPLCONFIGDIR="$TMPDIR/bapolar-matplotlib"
        export XDG_CACHE_HOME="$TMPDIR/bapolar-cache"
        export PYTHONNOUSERSITE=1
        mkdir -p "$DOT_SAGE" "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
        cp -R ${self} source
        chmod -R u+w source
        cd source
        export PYTHONPATH="$PWD"
      '';
    in
    {
      devShells.${system}.default = pkgs.mkShell {
        packages = runtimeTools;
        shellHook = ''
          # Support Sage's load/attach workflow from the checkout. Sage's
          # third-party Python packages are supplied by its pinned wrapper.
          export PYTHONPATH="$PWD"
          export PYTHONNOUSERSITE=1
        '';
      };

      packages.${system} = {
        inherit sage;
        inherit (solvers) scip frobby;
      };

      checks.${system} = {
        tests =
          pkgs.runCommand "bapolar-tests"
            {
              nativeBuildInputs = runtimeTools;
            }
            ''
              ${prepareCheck}
              make test
              # attach() uses the active IPython namespace in interactive Sage.
              sage --ipython -c 'from sage.all import *; load("all.py"); problems = [BorderApolarity(matrixmult_ti(2,2,2), backend=name) for name in ("z3", "scip_eager", "scip_lazy")]; assert all(not list(ba.get_ideals_for_tm(6,((1,1,0),),((2,1,0),(1,2,0)))) for ba in problems)'
              touch "$out"
            '';

        documents =
          let
            tex = pkgs.texliveSmall.withPackages (
              ps: with ps; [
                amscls
                amsmath
                amsfonts
                cm-super
                microtype
                geometry
              ]
            );
          in
          pkgs.runCommand "bapolar-documents"
            {
              nativeBuildInputs = [ tex ];
            }
            ''
              ${prepareCheck}
              for pass in 1 2 3; do
                pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error design.tex
              done
              mkdir -p "$out"
              cp design.pdf "$out/"
            '';
      };
    };
}
