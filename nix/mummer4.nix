{ stdenv, fetchurl, perl }:

stdenv.mkDerivation rec {
  pname = "mummer";
  version = "4.0.1";

  src = fetchurl {
    url = "https://github.com/mummer4/mummer/releases/download/v${version}/mummer-${version}.tar.gz";
    hash = "sha256-vCCuJwGgsuMj5OUVt8+hig8Ms0pP9YRLKJst4BVOPT4=";
  };

  nativeBuildInputs = [ perl ];
  enableParallelBuilding = true;
}
