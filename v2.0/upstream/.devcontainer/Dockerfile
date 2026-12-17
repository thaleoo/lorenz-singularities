# Development container for GitHub Codespaces (and VS Code Dev Containers).
# It has everything reproduce.sh needs: Python 3.13 with the pinned packages,
# Rust 1.97.0 through rustup, and the C compiler, make and m4 that rug needs
# to build GMP, MPFR and MPC.
FROM mcr.microsoft.com/devcontainers/python:1-3.13-bookworm

# The base image already has gcc, make and m4. No apt-get here: the image's
# Yarn package source can make apt-get update fail, and then Codespaces opens
# a recovery container without Rust or the Python packages.
RUN command -v cc && command -v make && command -v m4

ENV RUSTUP_HOME=/usr/local/rustup \
    CARGO_HOME=/usr/local/cargo \
    PATH=/usr/local/cargo/bin:$PATH
RUN curl --proto '=https' --tlsv1.2 -sSfo /tmp/rustup-init \
      "https://static.rust-lang.org/rustup/dist/$(uname -m)-unknown-linux-gnu/rustup-init" \
    && chmod +x /tmp/rustup-init \
    && /tmp/rustup-init -y --no-modify-path --profile minimal --default-toolchain 1.97.0 \
    && rm /tmp/rustup-init \
    && chmod -R a+w "$RUSTUP_HOME" "$CARGO_HOME"
# Login shells rebuild PATH from /etc/profile, so add cargo there too.
RUN printf '%s\n' \
      'export RUSTUP_HOME=/usr/local/rustup CARGO_HOME=/usr/local/cargo' \
      'case ":$PATH:" in *:/usr/local/cargo/bin:*) ;; *) PATH=/usr/local/cargo/bin:$PATH ;; esac' \
      > /etc/profile.d/rust.sh

COPY requirements.txt /tmp/requirements.txt
RUN pip install --no-cache-dir -r /tmp/requirements.txt \
    && rm /tmp/requirements.txt
