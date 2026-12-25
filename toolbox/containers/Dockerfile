# syntax=docker/dockerfile:1
# Everything the toolbox needs, including WSClean and AOFlagger. Build from the repository root:
#   docker build -f toolbox/containers/Dockerfile -t achird-radio:0.1.0 .
# Behind a proxy that signs TLS connections with its own certificate, add  --secret id=ca,src=/path/to/ca-bundle.crt
# The certificate is used during the build and does not end up in the image.
#
# Ubuntu 26.04 is used on purpose: it packages WSClean 3.7 with a working libradler. The WSClean package of 24.04 does not start.
FROM ubuntu:26.04 AS build
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
      ca-certificates python3-dev python3-venv g++ && rm -rf /var/lib/apt/lists/*
# Runs a command with the certificate from the build secret, if there is one
RUN printf '#!/bin/sh\nif [ -s /run/secrets/ca ]; then export SSL_CERT_FILE=/run/secrets/ca PIP_CERT=/run/secrets/ca; fi\nexec "$@"\n' > /usr/local/bin/with-ca \
      && chmod +x /usr/local/bin/with-ca
RUN --mount=type=secret,id=ca python3 -m venv /opt/uv && with-ca /opt/uv/bin/pip install --no-cache-dir uv==0.11.32
WORKDIR /src
# Dependencies first, so that a change in the code does not install them again
COPY pyproject.toml README.md LICENSE ./
COPY toolbox/pyproject.toml toolbox/uv.lock toolbox/README.md toolbox/
ENV UV_PROJECT_ENVIRONMENT=/opt/achird-radio UV_COMPILE_BYTECODE=1 UV_LINK_MODE=copy UV_PYTHON=/usr/bin/python3
RUN --mount=type=secret,id=ca cd toolbox && with-ca /opt/uv/bin/uv sync --frozen --no-dev --extra all --no-install-project --no-install-package achird --no-cache
COPY src src
COPY toolbox toolbox
RUN --mount=type=secret,id=ca cd toolbox && with-ca /opt/uv/bin/uv sync --frozen --no-dev --extra all --no-editable --no-cache

FROM ubuntu:26.04
LABEL org.opencontainers.image.title="Achird Radio" \
      org.opencontainers.image.version="0.1.0" \
      org.opencontainers.image.licenses="MIT"
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
      ca-certificates python3 libgomp1 wsclean aoflagger casacore-tools casacore-data && rm -rf /var/lib/apt/lists/*
COPY --from=build /opt/achird-radio /opt/achird-radio
# A home folder that any user can write to, for caches: containers often run with the user's own number (docker run -u)
RUN mkdir -m 1777 /work /home/achird-radio
ENV PATH=/opt/achird-radio/bin:$PATH HOME=/home/achird-radio MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1
WORKDIR /work
RUN achird-radio doctor && wsclean --version && aoflagger --version
CMD ["achird-radio", "--help"]
