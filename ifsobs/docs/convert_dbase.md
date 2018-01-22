

# convert_dbase


## Description
 A conversion tool to allow conversion of data from one file format to another (keeping the data model / schema the same).


## Usage
```fortran
     convert_dbase -i <input_dbase> -o <output_dbase> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii {OPTIONAL -np <npools> -r <root_table>}'
```


## Example
```fortran
 
     convert_dbase -i iasi.odb -o out.txt -f1 odb2 -f2 ascii

     convert_dbase -i sample.nc -o sample.odb -f1 netcdf -f2 odb2

   An odb1 example:

     export IOASSIGN=ECMA.obs/IOASSIGN
     export ODB_SRCPATH_ECMA=ECMA.obs
     export ODB_DATAPATH_ECMA=ECMA.obs
     export ODB_IO_METHOD=4
     export ODB_IO_GRPSIZE=48

     convert_dbase -i iasi.odb -o ECMA -f1 odb2 -f2 odb1 -np 48 -r @hdr
```
