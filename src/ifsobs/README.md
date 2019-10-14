ifsobs
======

**ifsobs** is an abstraction layer for observational data in IFS. It decouples the underlying data storage layer from the scientific observation-related code allowing different databases or file formats to be used seamlessly by IFS.

![ifsobs schematic](./ifsobs.png)

More generally it provides a convenient framework with which to work with observational data stored in different file formats. Several storage options are currently supported (all assumed to use the ODB Data Model / schema):

* ODB
* odb_api
* netcdf4
* hdf5
* ascii

ifsobs is written in Fortran using the object oriented features of Fortran 2003. Two main objects provide the foundation for ifsobs:

* dbase      : an abstract database class which defines a fixed interface for multiple database libraries. Data are input and output via dbase_view objects.
* dbase_view : encapsulates a view of the observational data and provides convenient data access and manipulation functions.

ifsobs defines the interface through which the IFS interacts with observational data; the IFS will only ever access and manipulate observational data through the dbase and dbase_view objects (and should never interact with the underlying database library directly).

Contents
--------
1. [Getting started](./docs/getting_started.md)
2. [Examples](./docs/examples.md)
3. [Reference guide](./docs/README.md)

