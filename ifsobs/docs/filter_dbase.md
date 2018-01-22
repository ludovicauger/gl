

# filter_dbase


## Description
 A tool to subset the contents of a database using a simple where expressions.


## Usage
```fortran
     filter_dbase -i <input_dbase> -o <output_dbase> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii -w <column><comparator><value>
```


## Example
```fortran
 
     filter_dbase -i iasi.odb -w "seqno>=2145" -o out.txt -f1 odb2 -f2 ascii
        Note: quotation marks around the -w expression are important to prevent command line redirection from ">"

   An odb1 example:

     export IOASSIGN=ECMA.obs/IOASSIGN
     export ODB_SRCPATH_ECMA=ECMA.obs
     export ODB_DATAPATH_ECMA=ECMA.obs
     export ODB_IO_METHOD=4
     export ODB_IO_GRPSIZE=48

     filter_dbase -i ECMA -w "obsvalue>273.15" -o ECMA -f1 odb1 -f2 odb1
```
