# source ./config.sh cray cray
#  or
# source ./config.sh linux
module unload odb_api
module unload odb
module unload netcdf4
module unload hdf5
module unload ecbuild
module unload grib_api
module unload eccodes

if [[ $1 == "cray" ]]; then

        module unload PrgEnv-cray
        module unload PrgEnv-gnu
        module unload PrgEnv-intel
        module unload cray-netcdf
        module unload cray-hdf5
fi

if [[ $1 == "cray" ]] && [[ $2 == "cray" ]]; then
        module load PrgEnv-cray
module unload cray-libsci
        module load odb_api/0.17.0
fi

if [[ $1 == "cray" ]] && [[ $2 == "gnu" ]]; then
        module load PrgEnv-gnu
        module load odb_api/0.17.0
fi

if [[ $1 == "cray" ]] && [[ $2 == "intel" ]]; then
        module load PrgEnv-intel
        module load odb_api/0.17.0
fi

if [[ $1 == "cray" ]]; then

        module unload cce
        module load cce/8.4.5
        export http_proxy="http://slb-proxy-web.ecmwf.int:3333/"
        module load cray-netcdf/4.3.2
        #module load cray-hdf5/1.8.16  # Need 1.8.17 installed
        module load numdiff
        module load cray-snplauncher

fi

[[ $1 == "cray" ]] || module load odb_api/0.17.0 # Note: if you want to use valgrind you have to use odb_api/0.16.2 which doesn't link to openssl
[[ $1 == "cray" ]] || module load netcdf4/4.4.1
[[ $1 == "cray" ]] || module load hdf5/1.8.17
[[ $1 == "cray" ]] || module load openmpi

module load odb/1.0.3
module load eccodes/2.2.0
module load ecbuild/2.2.0
module load cmake

