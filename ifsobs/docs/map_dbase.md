

# map_dbase


## Description
 Translates the schema of an input dataset according to the rules defined in the supplied configuration file. Output can be provided in any format supported by ifsobs.


## Usage
```fortran
       map_dbase -i <input_file> -o <output_dbase> -f1 netcdf|hdf -f2 odb1|odb2|ascii -m <mapping_file>
```


## Example
```fortran
 
           map_dbase -i gruan.nc -o newfile.odb -f1 netcdf -f2 odb2 -m my_mapping.dat
```
