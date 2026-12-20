# Pipeline image: Debian 12, Python 3.12 (snakemake, ogquery), R 4.2.2 with packages pinned to a Posit Package Manager
# snapshot, the command line tools the pipeline calls (bcftools + score plugins, plink, smr, DENTIST), Intel MKL for
# BLAS, and Ensembl VEP 112 (its cache and FASTA live on disk, in variant_annotation_dir).
#
# Build stages keep the image small: compilers, -dev headers and source trees stay in them, and the final stage only
# gets what is run, plus the runtime libraries the built R packages and tools link to.

ARG R_VERSION=4.2.2.20221110-2
ARG CRAN_SNAPSHOT=https://p3m.dev/cran/__linux__/bookworm/2026-08-10
ARG MKL_VERSION=2025.3

FROM debian:bookworm-slim AS build
ARG R_VERSION
ARG CRAN_SNAPSHOT
ARG MKL_VERSION
ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
      r-base-core=${R_VERSION} r-base-dev=${R_VERSION} r-recommended=${R_VERSION} \
      build-essential cmake gfortran git wget ca-certificates unzip gnupg \
      zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev libssl-dev libxml2-dev libhiredis-dev libgmp-dev \
      libmpfr-dev libglpk-dev libpng-dev libjpeg-dev libtiff-dev libfontconfig1-dev libfreetype6-dev \
      libharfbuzz-dev libfribidi-dev libicu-dev libuv1-dev \
      libdbi-perl libjson-perl libset-intervaltree-perl libperlio-gzip-perl libmodule-build-perl \
      libbio-db-hts-perl libarchive-zip-perl libwww-perl liblist-moreutils-perl libtext-csv-perl libjson-xs-perl

# R packages, with debug symbols, vignettes and tests stripped out. Package Manager has R 4.2 binaries for most
# packages; the rest (e.g. duckdb, igraph) compile from source, so give make every core
COPY docker/requirements.R /tmp/requirements.R
RUN MAKEFLAGS="-j$(nproc)" CRAN_SNAPSHOT=${CRAN_SNAPSHOT} Rscript /tmp/requirements.R && \
    find /usr/local/lib/R/site-library -name "*.so" -exec strip --strip-debug {} + && \
    rm -rf /usr/local/lib/R/site-library/*/doc /usr/local/lib/R/site-library/*/tests

# bcftools (built against htslib, so it links nothing from htslib at runtime) and the liftover plugin from score
RUN mkdir -p /opt/bcftools && cd /tmp && \
    git clone --depth 1 -b 1.23 --recurse-submodules --shallow-submodules https://github.com/samtools/htslib.git && \
    git clone --depth 1 -b 1.23 https://github.com/samtools/bcftools.git && \
    cd bcftools && make -j"$(nproc)" && \
    strip bcftools && cp bcftools /opt/bcftools/ && \
    wget -q https://software.broadinstitute.org/software/score/score_1.20-20240505.zip && \
    unzip score_1.20-20240505.zip liftover.so -d /opt/bcftools

# Statically linked tools
RUN mkdir -p /opt/bin && cd /tmp && \
    wget -q https://yanglab.westlake.edu.cn/software/smr/download/smr-1.3.1-linux-x86_64.zip && \
    unzip -j smr-1.3.1-linux-x86_64.zip smr-1.3.1-linux-x86_64/smr -d /opt/bin && \
    wget -q -O DENTIST.gz 'https://www.dropbox.com/scl/fi/1yna9rizfy6s0ixek0cca/DENTIST.1.3.0.0.gz?rlkey=0ak0cdsev152jteibceit4mje&dl=0' && \
    gunzip -c DENTIST.gz > /opt/bin/DENTIST && \
    wget -q https://s3.amazonaws.com/plink2-assets/alpha5/plink2_linux_x86_64_20240820.zip && \
    unzip plink2_linux_x86_64_20240820.zip plink2 -d /opt/bin && \
    chmod 755 /opt/bin/*

# The UCSC liftOver binary the pipeline runs from {data_dir}liftover/ needs libpng12, which Debian 12 no longer has
RUN mkdir -p /opt/lib && cd /tmp && \
    wget -q http://snapshot.debian.org/archive/debian/20160413T160058Z/pool/main/libp/libpng/libpng12-0_1.2.54-6_amd64.deb && \
    dpkg-deb -x libpng12-0_1.2.54-6_amd64.deb libpng12 && \
    find libpng12 -name "libpng12.so.0*" -exec cp -a {} /opt/lib/ \;

# Ensembl VEP 112, using Debian's Bio::DB::HTS instead of building its own htslib
RUN cd /opt && \
    git clone --depth 1 -b release/112 https://github.com/Ensembl/ensembl-vep.git && \
    cd ensembl-vep && \
    perl INSTALL.pl --AUTO a --NO_UPDATE --NO_TEST --NO_HTSLIB && \
    rm -rf .git t travisci docker examples

# MKL: only the CPU libraries libmkl_rt dispatches to (no SYCL/GPU, MPI, TBB or ILP64 variants), plus Intel OpenMP.
# R loads GNU OpenMP, so libmkl_rt picks the GNU threading layer for R
RUN wget -qO- https://apt.repos.intel.com/intel-gpg-keys/GPG-PUB-KEY-INTEL-SW-PRODUCTS.PUB | \
      gpg --dearmor > /usr/share/keyrings/oneapi-archive-keyring.gpg && \
    echo "deb [signed-by=/usr/share/keyrings/oneapi-archive-keyring.gpg] https://apt.repos.intel.com/oneapi all main" \
      > /etc/apt/sources.list.d/oneAPI.list && \
    apt-get update && \
    apt-get install -y --no-install-recommends intel-oneapi-mkl-core-${MKL_VERSION} && \
    mkdir -p /opt/mkl/lib && \
    cd /opt/intel/oneapi/mkl/${MKL_VERSION}/lib && \
    cp -a libmkl_rt.so* libmkl_core.so* libmkl_intel_lp64.so* libmkl_intel_thread.so* libmkl_gnu_thread.so* \
      libmkl_sequential.so* libmkl_def.so* libmkl_mc3.so* libmkl_avx2.so* libmkl_avx512.so* libmkl_vml_*.so* \
      /opt/mkl/lib/ && \
    cp -a /opt/intel/oneapi/compiler/${MKL_VERSION}/lib/libiomp5.so /opt/mkl/lib/

# The Debian packages that provide the shared libraries everything above links to, for the final stage
# (Debian 12 has merged /usr, and dpkg knows each library by either its /lib or its /usr/lib path, so try both).
# A library ldd can't find would be missing from the final image too, so stop the build. RcppParallel's bundled TBB
# libraries link each other with no rpath (RcppParallel loads them itself), so ldd is given their folder.
RUN missing=$(find /usr/local/lib/R/site-library /opt/bcftools /opt/bin -type f \( -name "*.so" -o -perm -u+x \) \
      -exec env LD_LIBRARY_PATH=/usr/local/lib/R/site-library/RcppParallel/lib ldd {} + 2>/dev/null | \
      grep "not found" | sort -u) && \
    if [ -n "${missing}" ]; then echo "Missing shared libraries: ${missing}" && exit 1; fi && \
    find /usr/local/lib/R/site-library /opt/bcftools /opt/bin -type f \( -name "*.so" -o -perm -u+x \) \
      -exec ldd {} + 2>/dev/null | awk '/=> \// {print $3}' | xargs -r realpath | sort -u | \
      while read -r lib; do dpkg -S "${lib}" 2>/dev/null || dpkg -S "${lib#/usr}" 2>/dev/null; done | \
      cut -d: -f1 | sort -u | grep -v -x "r-base-core" > /opt/runtime_packages.txt


# Python packages in a venv (snakemake's datrie needs a compiler on Python 3.12), copied whole into the final stage
FROM python:3.12-slim-bookworm AS python-build
RUN apt-get update && apt-get install -y --no-install-recommends build-essential
COPY docker/requirements.txt /tmp/requirements.txt
RUN python -m venv /opt/venv && \
    /opt/venv/bin/pip install --no-cache-dir -r /tmp/requirements.txt


FROM python:3.12-slim-bookworm
ARG R_VERSION
ENV DEBIAN_FRONTEND=noninteractive

COPY --from=build /opt/runtime_packages.txt /tmp/runtime_packages.txt
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
      r-base-core=${R_VERSION} r-recommended=${R_VERSION} \
      $(cat /tmp/runtime_packages.txt) \
      pandoc plink1.9 git make procps rsync openssh-client jq ca-certificates \
      libdbi-perl libjson-perl libjson-xs-perl libset-intervaltree-perl libperlio-gzip-perl libbio-db-hts-perl \
      liblist-moreutils-perl libtext-csv-perl libwww-perl && \
    apt-get clean && rm -rf /var/lib/apt/lists/* /usr/share/doc/* /usr/share/man/* /tmp/*

COPY --from=python-build /opt/venv /opt/venv
COPY --from=build /usr/local/lib/R/site-library /usr/local/lib/R/site-library
COPY --from=build /opt/bcftools /home/bcftools
COPY --from=build /opt/bin /usr/local/bin
COPY --from=build /opt/lib /usr/local/lib
COPY --from=build /opt/ensembl-vep /home/ensembl-vep
COPY --from=build /opt/mkl/lib /opt/intel/oneapi/mkl/latest/lib
RUN echo /opt/intel/oneapi/mkl/latest/lib > /etc/ld.so.conf.d/mkl.conf && ldconfig

ENV BCFTOOLS_PLUGINS=/home/bcftools
ENV LD_PRELOAD=/opt/intel/oneapi/mkl/latest/lib/libmkl_rt.so
ENV PATH="/opt/venv/bin:/home/ensembl-vep:${PATH}"
ENV PERL5LIB="/home/ensembl-vep"

CMD ["/bin/bash"]
