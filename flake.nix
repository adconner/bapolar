{
  description = "Weak border apolarity: SageMath development and audit environment";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/31ecbaca1bdefa45dffc409f0250bd8039ea0010";
    # This is the working Pweave package used by the original shell.
    nixpkgs-pweave.url = "github:NixOS/nixpkgs/dd468156849bd7da0c93eec88d89cd5a7ea842b1";
  };

  outputs =
    {
      self,
      nixpkgs,
      nixpkgs-pweave,
    }:
    let
      system = "x86_64-linux";
      pkgs = import nixpkgs { inherit system; };
      pweavePkgs = import nixpkgs-pweave { inherit system; };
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

      # Expose Pweave's commands without propagating its Python 3.12 packages
      # into Sage's Python environment or compiler flags.
      pweaveTools = pkgs.runCommand "bapolar-pweave-tools" { } ''
        mkdir -p "$out/bin"
        ln -s ${pweavePkgs.python3Packages.pweave}/bin/ptangle "$out/bin/ptangle"
        ln -s ${pweavePkgs.python3Packages.pweave}/bin/pweave "$out/bin/pweave"
      '';

      tex = pkgs.texliveSmall.withPackages (
        ps: with ps; [
          amscls
          amsmath
          amsfonts
          cm-super
          rsfs
          microtype
          geometry
          minted
        ]
      );

      runtimeTools = [
        sage
        solvers.scip
        solvers.frobby
        pkgs.z3
        pkgs.gnumake
        pkgs.stdenv.cc
        pkgs.pkg-config
        pweaveTools
      ];
      documentTools = [
        tex
        pkgs.latexminted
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
        packages = runtimeTools ++ documentTools;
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

      formatter.${system} = pkgs.nixfmt;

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
          pkgs.runCommand "bapolar-documents"
            {
              nativeBuildInputs = [
                pkgs.gnumake
                pweaveTools
              ]
              ++ documentTools;
            }
            ''
              ${prepareCheck}
              make pdfs
              mkdir -p "$out"
              cp bapolar.pdf design.pdf "$out/"
            '';
      };
    };
}
