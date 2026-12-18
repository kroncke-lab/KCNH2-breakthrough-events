# Reproducible environment for the KCNH2 breakthrough-event analysis: Python 3.12 + R 4.4.1. The figure font is in fonts/.
# Build:  docker build -t kcnh2-breakthrough -f Dockerfile .      (from the repository root)
# Run:    docker run --rm --user "$(id -u):$(id -g)" -v "$PWD":/work kcnh2-breakthrough make synthetic
#         (--user lets the container write results into the mounted clone on Linux hosts)
# Built and tested on Linux x86_64 (Docker 29): make check, make figures and make synthetic pass.
FROM mambaorg/micromamba:2.0.5

USER root
RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates \
 && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml requirements-lock.txt /tmp/env/
RUN micromamba install -y -n base -f /tmp/env/environment.yml && micromamba clean -a -y
ARG MAMBA_DOCKERFILE_ACTIVATE=1
RUN Rscript --vanilla -e 'install.packages("https://cloud.r-project.org/src/contrib/Archive/survival/survival_3.6-4.tar.gz", repos=NULL, type="source"); stopifnot(packageVersion("survival") == "3.6.4")'
RUN pip install --no-cache-dir --no-deps -r /tmp/env/requirements-lock.txt

# Fixed locale, time zone, hashing and thread counts; fixed PDF dates (matplotlib honours SOURCE_DATE_EPOCH).
ENV LANG=C.UTF-8 LC_ALL=C.UTF-8 TZ=UTC PYTHONHASHSEED=0 \
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    MPLBACKEND=Agg MPLCONFIGDIR=/tmp/matplotlib SOURCE_DATE_EPOCH=1767225600

WORKDIR /work
COPY --chown=$MAMBA_USER:$MAMBA_USER . /work
RUN pip install --no-cache-dir --no-deps -e .
CMD ["bash"]
