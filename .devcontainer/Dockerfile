FROM ubuntu:24.04

RUN apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        build-essential \
        ca-certificates \
        curl \
        gdb \
        git \
        libasan8 \
        libblas-dev \
        liblapack-dev \
        libubsan1 \
        openssh-client \
        python3 \
        ripgrep \
    && rm -rf /var/lib/apt/lists/*

# Opt in to ASan/UBSan with -fsanitize=address,undefined at compile and link time.
# Leave compiler flags in the existing GCC makefiles and VS Code task unchanged.
WORKDIR /workspace/RTKLIB

CMD ["/bin/bash"]
