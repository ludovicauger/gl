subroutine read_hdf5_2d_integer(filename,groupname,dsetname,nlons,nlats,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: nlats,nlons,error
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: dsetname 

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier
  INTEGER(HID_T) :: dset_id   ! Dataset identifier  
  INTEGER(HID_T) :: dspace_id ! Dataspace identifier 
  INTEGER(HSIZE_T), DIMENSION(2) :: ddims    ! Data dimension sizes 
  INTEGER(HSIZE_T), DIMENSION(2) :: dmaxdims ! Max. data dimension sizes

  integer, dimension(nlons,nlats) :: datafield 



  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5dopen_f (group_id, dsetname, dset_id, error) 

  ! Get field dimensions
  CALL h5dget_space_f (dset_id, dspace_id, error)
  CALL h5sget_simple_extent_dims_f (dspace_id, ddims, dmaxdims, error)


!  write(6,*)'CIMSS dimensions',ddims(1),ddims(2),nlons,nlats

  if(ddims(1)/=nlons) then
     write(6,*) 'Number of longitudes does not agree in read emissivities'
     write(6,*) 'numLons=',ddims(1),'  nlons=',nlons
     stop
  endif

  if(ddims(2)/=nlats) then
     write(6,*) 'Number of latitudes does not agree in read emissivities'
     write(6,*) 'numLats=',ddims(2),'  nlats=',nlats
     stop
  endif

  ! Read the dataset
  CALL h5dread_f (dset_id, H5T_NATIVE_INTEGER, datafield, ddims, error)
!  CALL h5dread_f (dset_id, H5T_STD_I16LE, datafield, ddims, error)
!  CALL h5dread_f (dset_id, H5T_STD_U8LE, datafield, ddims, error)

!  write(6,*) 'DATAFIELD (integer)', datafield(1,1), datafield(1000,1000)

end subroutine read_hdf5_2d_integer




subroutine read_hdf5_1d_real(filename,groupname,dsetname,ndata,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: ndata,error
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: dsetname

  INTEGER(HID_T)   :: file_id   ! File identifier 
  INTEGER(HID_T)   :: group_id  ! Group identifier
  INTEGER(HID_T)   :: dset_id   ! Dataset identifier  
  INTEGER(HID_T)   :: dspace_id ! Dataspace identifier 
  INTEGER(HSIZE_T),dimension(1) :: ddims    ! Data dimension sizes 
  INTEGER(HSIZE_T),dimension(1) :: dmaxdims ! Max. data dimension sizes

  real, dimension(ndata) :: datafield 



  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5dopen_f (group_id, dsetname, dset_id, error) 

  ! Get field dimensions
  CALL h5dget_space_f (dset_id, dspace_id, error)
  CALL h5sget_simple_extent_dims_f (dspace_id, ddims, dmaxdims, error)


!  write(6,*)'CIMSS dimensions',ddims(1),ddims(2),nlons,nlats

  if(ddims(1)/=ndata) then
     write(6,*) 'Number of longitudes does not agree in read emissivities'
     write(6,*) 'numLons=',ddims(1),'  ndata=',ndata
     stop
  endif


  ! Read the dataset
  CALL h5dread_f (dset_id, H5T_NATIVE_REAL, datafield, ddims, error)
!  CALL h5dread_f (dset_id, H5T_IEEE_F64LE, datafield, ddims, error)

!  write(6,*) 'DATAFIELD (real)', datafield(1), datafield(ddims)

end subroutine read_hdf5_1d_real



subroutine read_hdf5_2d_real(filename,groupname,dsetname,nlons,nlats,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: nlats,nlons,error
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: dsetname

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier
  INTEGER(HID_T) :: dset_id   ! Dataset identifier  
  INTEGER(HID_T) :: dspace_id ! Dataspace identifier 
  INTEGER(HSIZE_T), DIMENSION(2) :: ddims    ! Data dimension sizes 
  INTEGER(HSIZE_T), DIMENSION(2) :: dmaxdims ! Max. data dimension sizes

  real, dimension(nlons,nlats) :: datafield 



  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5dopen_f (group_id, dsetname, dset_id, error) 

  ! Get field dimensions
  CALL h5dget_space_f (dset_id, dspace_id, error)
  CALL h5sget_simple_extent_dims_f (dspace_id, ddims, dmaxdims, error)


  write(6,*)'Dimensions',ddims(1),ddims(2),nlons,nlats

  if(ddims(1)/=nlons) then
     write(6,*) 'Number of longitudes does not agree in read emissivities'
     write(6,*) 'numLons=',ddims(1),'  nlons=',nlons
     stop
  endif

!  if(ddims(2)/=nlats) then
!     write(6,*) 'Number of latitudes does not agree in read emissivities'
!     write(6,*) 'numLats=',ddims(2),'  nlats=',nlats
!     stop
!  endif

  ! Read the dataset
  CALL h5dread_f (dset_id, H5T_NATIVE_REAL, datafield, ddims, error)
!  CALL h5dread_f (dset_id, H5T_IEEE_F64LE, datafield, ddims, error)

!  write(6,*) 'DATAFIELD (real)', datafield(1,1), datafield(ddims(1),ddims(2))

end subroutine read_hdf5_2d_real





subroutine read_hdf5_3d_real(filename,groupname,dsetname,nlons,nlats,ndata,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: nlats,nlons,ndata,error
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: dsetname

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier
  INTEGER(HID_T) :: dset_id   ! Dataset identifier  
  INTEGER(HID_T) :: dspace_id ! Dataspace identifier 
  INTEGER(HSIZE_T), DIMENSION(3) :: ddims    ! Data dimension sizes 
  INTEGER(HSIZE_T), DIMENSION(3) :: dmaxdims ! Max. data dimension sizes

  real, dimension(ndata,nlons,nlats) :: datafield 



  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5dopen_f (group_id, dsetname, dset_id, error) 

  ! Get field dimensions
  CALL h5dget_space_f (dset_id, dspace_id, error)
  CALL h5sget_simple_extent_dims_f (dspace_id, ddims, dmaxdims, error)


!  write(6,*)'CIMSS dimensions',ddims(2),ddims(3),nlons,nlats

  if(ddims(2)/=nlons) then
     write(6,*) 'Number of longitudes does not agree in read emissivities'
     write(6,*) 'numLons=',ddims(2),'  nlons=',nlons
     stop
  endif

  if(ddims(3)/=nlats) then
     write(6,*) 'Number of latitudes does not agree in read emissivities'
     write(6,*) 'numLats=',ddims(3),'  nlats=',nlats
     stop
  endif

  ! Read the dataset
  CALL h5dread_f (dset_id, H5T_NATIVE_REAL, datafield, ddims, error)
!  CALL h5dread_f (dset_id, H5T_IEEE_F64LE, datafield, ddims, error)

!  write(6,*) 'DATAFIELD (real)', datafield(1,1), datafield(ddims(1),ddims(2))

end subroutine read_hdf5_3d_real




subroutine read_hdf5_attribute_real(filename,groupname,attrname,dim,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: error,dim
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: attrname

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier
  INTEGER(HID_T) :: dset_id   ! Dataset identifier  
  INTEGER(HID_T) :: dspace_id ! Dataspace identifier 
  INTEGER(HID_T) :: attr_id   ! Attribute identifier 
  INTEGER(HID_T) :: type_id   ! Datatype identifier 
  INTEGER(HSIZE_T), DIMENSION(dim) :: ddims    ! Data dimension sizes 
!  INTEGER(HSIZE_T), DIMENSION(2) :: dmaxdims ! Max. data dimension sizes


  real, dimension(dim) :: datafield 


  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5aopen_name_f (group_id, attrname, attr_id, error) 

  CALL H5Aget_type_f(attr_id,type_id,error)

  ! Read the attribute
  CALL h5aread_f (attr_id, H5T_NATIVE_REAL, datafield, ddims, error)

end subroutine read_hdf5_attribute_real


subroutine read_hdf5_attribute_int(filename,groupname,attrname,dim,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: error,dim
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: attrname

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier
  INTEGER(HID_T) :: dset_id   ! Dataset identifier  
  INTEGER(HID_T) :: dspace_id ! Dataspace identifier 
  INTEGER(HID_T) :: attr_id   ! Attribute identifier 
  INTEGER(HID_T) :: type_id   ! Datatype identifier 
  INTEGER(HSIZE_T), DIMENSION(dim) :: ddims    ! Data dimension sizes 
!  INTEGER(HSIZE_T), DIMENSION(2) :: dmaxdims ! Max. data dimension sizes

  integer, dimension(dim) :: datafield 


  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5aopen_name_f (group_id, attrname, attr_id, error) 

  CALL H5Aget_type_f(attr_id,type_id,error)

  ! Read the attribute
  CALL h5aread_f (attr_id, H5T_NATIVE_INTEGER, datafield, ddims, error)


end subroutine read_hdf5_attribute_int


subroutine read_hdf5_attribute_str(filename,groupname,attrname,dim,datafield)

  USE HDF5 ! This module contains all necessary modules 

  implicit none

  integer          :: error,dim
  character(len=*) :: filename
  character(len=*) :: groupname
  character(len=*) :: attrname

  INTEGER(HID_T) :: file_id   ! File identifier 
  INTEGER(HID_T) :: group_id  ! Group identifier
  INTEGER(HID_T) :: dset_id   ! Dataset identifier  
  INTEGER(HID_T) :: aspace_id ! Attribute space identifier 
  INTEGER(HID_T) :: attr_id   ! Attribute identifier 
  INTEGER(HID_T) :: type_id   ! Datatype identifier 
  INTEGER(HSIZE_T), DIMENSION(dim) :: ddims    ! Data dimension sizes 
!  INTEGER(HSIZE_T), DIMENSION(2) :: dmaxdims ! Max. data dimension sizes

  character(len=40) :: datafield 


  ! Initialize FORTRAN predefined datatypes 
  CALL h5open_f (error) 

  ! Open an existing file, group and dataset 
  CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, error) 
  CALL h5gopen_f (file_id, groupname, group_id, error) 
  CALL h5aopen_name_f (group_id, attrname, attr_id, error) 

  CALL h5aget_space_f (attr_id, aspace_id, error)
  CALL H5Aget_type_f(attr_id,type_id,error)


  ! Read the attribute
  CALL h5aread_f (attr_id, type_id, datafield, ddims, error)


end subroutine read_hdf5_attribute_str
