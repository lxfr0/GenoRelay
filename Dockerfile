# Dockerfile
#
# Purpose : run GenoRelay with nothing installed but Docker. The image installs the
#           package and runs the 50 tests while it builds, so a successful build is itself
#           a check that the tool works on that machine.
# Inputs  : this repository as the build context.
# Outputs : an image whose entry point is the genorelay command, carrying the example
#           cohort, the tests, the validation script and the analysis plans.
#
# Part of GenoRelay, https://github.com/lxfr0/GenoRelay
# Author: Alexander Rahman. Licence: MIT.
# GenoRelay: a ready-to-run image, so nothing has to be installed by hand.
#
#   docker build -t genorelay .
#   docker run --rm genorelay compare --routes examples/example_routes.csv \
#       --pair-a CXCL12_CXCR4 --pair-b APP_CD74
#
# To work on your own data, mount the folder that holds it:
#
#   docker run --rm -v "$PWD":/data genorelay rank --routes /data/my_routes.csv \
#       --panel CXCL12_CXCR4 --out /data/decisions.csv
#
FROM python:3.12-slim

LABEL org.opencontainers.image.title="GenoRelay"
LABEL org.opencontainers.image.description="Rank cell-cell signalling routes by recurrence and by within-patient distinctiveness against expression-matched references."
LABEL org.opencontainers.image.licenses="MIT"
LABEL org.opencontainers.image.source="https://github.com/lxfr0/GenoRelay"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1

WORKDIR /opt/genorelay

# Dependency metadata first, so edits to the source do not rebuild the dependency layer.
COPY pyproject.toml README.md LICENSE ./
COPY src ./src

RUN pip install --no-cache-dir .

# Everything a reader needs to reproduce the quickstart and the tests.
COPY examples ./examples
COPY tests ./tests
COPY validation ./validation
COPY plans ./plans

RUN pip install --no-cache-dir pytest && pytest -q

ENTRYPOINT ["genorelay"]
CMD ["--help"]
