# popkin+ applet Developer README 

This file documents how to build an applet from popkin+ C++ package for a macOS using Docker.

## Creating an skeleton of applet 

To initialize the applet framework, run the following command in your terminal and follow the interactive prompts:

```
dx-app-wizard
```

Once the skeleton is generated, customize the execution logic in `src/popkinplus-applet.sh` and define the runtime requirements (such as instance type and input/output specifications) in `dxapp.json`.


## Compiling the popkin+ package using Docker

Since the UKBB-RAP are based on Ubuntu machine, we need to compile the source codes within the Ubuntu Docker image used by DNAnexus, or compile it on a compatible Ubuntu machine and upload it. For macOS user, here's how you can compile a proper binary on macOS using Docker.

1. Install Docker (if not installed): https://www.docker.com/products/docker-desktop
2. Run an Ubuntu 24.04 container and compile inside:

```
docker run --rm --platform linux/amd64 -it -v "$PWD":/src -w /src ubuntu:24.04 bash
apt update && apt install -y cmake g++
mkdir -p build
cd build
cmake ..
make
```

3. Then exit the docker container by `exit` and confirm

```
cd build
file popkin+
```

You should now see:

```
ELF 64-bit LSB executable, x86-64, ...
```

4. Move the `popkin+` binary into the folder `resources/usr/bin`.


