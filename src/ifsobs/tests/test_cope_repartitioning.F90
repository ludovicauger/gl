program main

   use dbase_view_mod
   use dbase_factory_mod
   use dbase_view_distribute_mod
   use partition_dbase_mod
   use mpl_module
   use ll_mod

   implicit none

   integer(kind=jpin)                :: rc
   character(len=strlen)             :: filelist_filename
   character(len=strlen)             :: in_dbase_format
   character(len=strlen)             :: internal_dbase_format
   type(dbase_factory)               :: db_factory
   class(dbase), pointer             :: in_dbase => null()
   class(dbase), pointer             :: internal_dbase => null()
   integer(kind=jpin)                :: internal_npools
   integer(kind=jpin)                :: nproc
   integer(kind=jpin)                :: procid
   
   call mpl_init()
   nproc  = mpl_nproc()
   procid = mpl_myrank()

   ! Configuration
   in_dbase_format       = "odb2"
   internal_dbase_format = "odb2"

   internal_npools = 24

   filelist_filename = filename_from_keys()
   
   ! Use a factory to initialize the database objects
   call db_factory%init(in_dbase_format)
   in_dbase => db_factory%create_dbase(nproc,procid)

   call db_factory%init(internal_dbase_format)
   internal_dbase => db_factory%create_dbase(nproc,procid)

   ! Open the databases
   rc = in_dbase%open(filelist_filename,"r")
   rc = internal_dbase%open("test_{poolno}.odb","new",npools = internal_npools)

   ! Repartition the database
   rc = repartition_dbase(in_dbase,internal_dbase,IFSOBS_PARTITION_ROUND_ROBIN)
   
   rc = internal_dbase%close(save=.true.)
   rc = in_dbase%close()

   ! Tidy up
   call in_dbase%destroy()
   call internal_dbase%destroy()

   call db_factory%final()

   call mpl_end()

contains

   function filename_from_keys() result(filename)
      implicit none
      character(len=strlen)         :: filename
  
      ! A place-holder function

      filename = "{cope_demo_filelist.txt}"
 
   end function filename_from_keys


end program main
