# Codespaces / devcontainer image for "The Art of writing Runge-Kutta Codes in C++".
# Base: Microsoft's C++ devcontainer (Ubuntu 24.04, g++ 13, CMake 3.28, Ninja, gdb, valgrind).
FROM mcr.microsoft.com/devcontainers/cpp:1-ubuntu-24.04

ARG EIGEN_VERSION=5.0.1

# Python side for plotting and reference solutions (also gives VS Code a Jupyter kernel).
RUN apt-get update \
 && export DEBIAN_FRONTEND=noninteractive \
 && apt-get install -y --no-install-recommends \
        python3-numpy python3-scipy python3-matplotlib python3-ipykernel python3-pip \
 && apt-get clean && rm -rf /var/lib/apt/lists/*

# Offline copy of Eigen, used by CMake FetchContent instead of downloading (see CMakeLists.txt).
RUN mkdir -p /opt/eigen \
 && curl -fsSL "https://gitlab.com/libeigen/eigen/-/archive/${EIGEN_VERSION}/eigen-${EIGEN_VERSION}.tar.gz" \
    | tar -xz -C /opt/eigen --strip-components=1

ENV EIGEN_SOURCE_DIR=/opt/eigen \
    CMAKE_GENERATOR=Ninja
