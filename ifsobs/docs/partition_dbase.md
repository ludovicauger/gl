

# partition_dbase


## Description
 A tool to partition, or re-partition a database.  e.g. can be used to split a file n times.


## Usage
```fortran
     partition_dbase -i <input_dbase> -o <output_dbase> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii -inp <npools input db> -outp <npools output db> {OPTIONAL -d <partition method> -r <root_table>}'
```


## Example
```fortran
 
     partition_dbase -i iasi.odb -o iasi_{poolno}.odb -f1 odb2 -f2 odb2 -inp 1 -outp 24

```
