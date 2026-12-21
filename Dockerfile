# MAC++ (neu-autonomy/MACpp): "Practical and Performant Enhancements for
# Maximization of Algebraic Connectivity" (ICRA 2026), headless replication.
#
# The paper's MATLAB code runs under GNU Octave (no MATLAB licence); small
# shims for MATLAB-only functions live in docker/octave_compat. The C++
# library in cpp/ is built too and used as a cross-check.
#
# Build:
#   docker build -t osrr/neu-autonomy__macpp:demo .
# Run (Table II, Intel row: Frank-Wolfe step-size variants, ~2 min on 3 CPUs):
#   docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void osrr/neu-autonomy__macpp:demo
# Prints "[demo] RESULT: PASS|FAIL". Set MAC_OUT=<dir> (with a bind mount) to
# keep the CSV; MAC_VARIANTS / MAC_MAXITER / MAC_PCT tune the Octave run.
FROM gnuoctave/octave:9.4.0

ARG SPECTRA_COMMIT=3133be5cc3c6a7f442a0623c2ecbdbab3b34e9dd
ARG INTEL_URL="https://www.dropbox.com/s/vcz8cag7bo0zlaj/input_INTEL_g2o.g2o?dl=1"
ARG INTEL_SHA256=e648e42b1f24ab01cce76f56c8d8dad0b606f712afe2b92356bf26f195c602be

RUN apt-get update \
 && apt-get install -y --no-install-recommends libeigen3-dev python3 ca-certificates curl git \
 && rm -rf /var/lib/apt/lists/*

# Intel lab pose graph (Carlone's input_INTEL_g2o.g2o, 1228 poses, 1483 edges),
# the file test_fw_mac_linesearch_g2o.m reads as data/input_INTEL.
RUN mkdir -p /opt/data \
 && curl -fsSL -o /opt/data/input_INTEL_g2o.g2o "$INTEL_URL" \
 && echo "$INTEL_SHA256  /opt/data/input_INTEL_g2o.g2o" | sha256sum -c -

COPY . /opt/macpp

# Spectra is a git submodule (cpp/external/spectra); pin the recorded commit.
RUN rm -rf /opt/macpp/cpp/external/spectra \
 && git clone -q https://github.com/yixuan/spectra /opt/macpp/cpp/external/spectra \
 && git -C /opt/macpp/cpp/external/spectra checkout -q "$SPECTRA_COMMIT"

# C++ library + examples (upstream CMakeLists uses -O3 -march=native) and the
# replication cross-check driver, compiled with the same flags (mixing
# -march=native and generic Eigen code segfaults); at most 3 build jobs.
RUN cmake -S /opt/macpp/cpp -B /opt/macpp/cpp/build -DCMAKE_BUILD_TYPE=Release \
 && cmake --build /opt/macpp/cpp/build -j3 \
 && g++ -std=c++17 -O3 -march=native -DNDEBUG -fopenmp \
      -I/opt/macpp/cpp/include -I/opt/macpp/cpp/external/spectra/include -I/usr/include/eigen3 \
      /opt/macpp/docker/demo/intel_mac_cpp.cpp /opt/macpp/cpp/build/libmac_solver.a \
      -o /usr/local/bin/intel_mac_cpp

# Octave shims: copy Octave's own eigs to octave_eigs.m so docker/octave_compat/eigs.m
# can translate MATLAB's 'largestabs'/'smallestabs' selectors and delegate to it.
RUN sed 's/^function varargout = eigs (varargin)/function varargout = octave_eigs (varargin)/' \
      "$(octave-cli --eval 'disp(file_in_loadpath("eigs.m"))' | tail -1)" \
      > /opt/macpp/docker/octave_compat/octave_eigs.m \
 && grep -q '^function varargout = octave_eigs' /opt/macpp/docker/octave_compat/octave_eigs.m \
 && echo "warning('off', 'Octave:shadowed-function'); addpath('/opt/macpp/docker/octave_compat');" \
      >> /usr/local/share/octave/site/m/startup/octaverc

RUN useradd -m -s /bin/bash macpp
USER macpp
WORKDIR /home/macpp
ENV MAC_REPO=/opt/macpp MAC_DATA=/opt/data
CMD ["/opt/macpp/docker/demo/run_demo.sh"]
