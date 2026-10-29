{
  system ? builtins.currentSystem,
}:

# Keep legacy nix-shell users on exactly the same locked development shell.
(builtins.getFlake (toString ./.)).devShells.${system}.default
