

# cat_dbase


## Description
 A tool to append the contents from database1 onto the contents of database2.


## Usage
```fortran
     cat_dbase -i1 <input_dbase1> -i2 <input_dbase2> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii
```


## Example
```fortran
 
     cat_dbase -i1 iasi.nc -i new_iasi.nc -f1 nc -f2 nc

   An odb1 example:

     export IOASSIGN=ECMA.obs/IOASSIGN
     export ODB_SRCPATH_ECMA=ECMA.obs
     export ODB_DATAPATH_ECMA=ECMA.obs
     export ODB_IO_METHOD=4
     export ODB_IO_GRPSIZE=48

     cat_dbase -i1 iasi.odb -i2 ECMA -f1 odb2 -f2 odb1
```
