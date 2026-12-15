# tomov2023-repro: MATLAB Runtime R2021a + compiled analysis/figure code + Tetrad (Fig 7).
# No MATLAB license needed at runtime.
#
# Build (from the repo root, after compiling with docker/build_compiled.m into docker/app/):
#   docker build -f docker/Dockerfile -t tomov2023-repro .
# Run (dataset = local copy of OpenNeuro ds004323 incl. derivatives/tomov2023repro):
#   docker run --rm -v /path/to/ds004323:/data:ro -v $PWD/out:/out tomov2023-repro "make_figures()"
FROM ubuntu:20.04

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates wget unzip \
        libxt6 libxext6 libxmu6 libxrender1 libxtst6 libxi6 libxrandr2 libxcomposite1 libxcursor1 \
        libxdamage1 libxfixes3 libxft2 libxinerama1 libxss1 libx11-xcb1 libgtk2.0-0 libnss3 libasound2 \
        libgbm1 libglu1-mesa libfontconfig1 libfreetype6 fonts-dejavu-core \
        openjdk-11-jdk-headless graphviz \
    && rm -rf /var/lib/apt/lists/*

# MATLAB Runtime R2021a (base release, matching the compiler used: 9.10.0.1602886)
ARG MCR_URL=https://ssd.mathworks.com/supportfiles/downloads/R2021a/Release/0/deployment_files/installer/complete/glnxa64/MATLAB_Runtime_R2021a_glnxa64.zip
RUN mkdir /tmp/mcr && cd /tmp/mcr && wget -q "$MCR_URL" -O mcr.zip && unzip -q mcr.zip && \
    ./install -mode silent -agreeToLicense yes -destinationFolder /opt/mcr && \
    cd / && rm -rf /tmp/mcr
ENV MCR_ROOT=/opt/mcr/v910

# Compiled app (output of build_compiled.m) and auxiliary code
COPY docker/app/tomov2023 /opt/tomov2023/tomov2023
COPY docker/entrypoint.sh /opt/tomov2023/entrypoint.sh
COPY fig7_tetrad /opt/tomov2023/fig7_tetrad
RUN chmod -R a+rX /opt/tomov2023 && chmod 755 /opt/tomov2023/tomov2023 /opt/tomov2023/entrypoint.sh

# Default locations (override with -e). See matlab/analysis/repro_config.m.
ENV TOMOV2023_DATASET=/data \
    TOMOV2023_OUT_DIR=/out \
    TOMOV2023_WORK_DIR=/work \
    MCR_CACHE_ROOT=/tmp/mcr_cache
RUN mkdir -p /out /work /tmp/mcr_cache && chmod 777 /out /work /tmp/mcr_cache

WORKDIR /work
ENTRYPOINT ["/opt/tomov2023/entrypoint.sh"]
CMD []
