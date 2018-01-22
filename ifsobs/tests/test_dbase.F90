program main
   use dbase_view_mod
   use dbase_factory_mod

   implicit none

   integer(kind=jpin)                :: rc
   character(len=strlen)             :: infile
   character(len=strlen)             :: informat
   type(dbase_factory)               :: db_factory
   class(dbase), pointer             :: db => null()
   type(dbase_view)                  :: in_view
   type(dbase_view)                  :: out_view
   logical                           :: same
   logical                           :: llfail

   llfail = .false.

   ! Parse command line arguments
   call parse_user_arguments(infile,informat)

   write(0,*) 'Starting : Unit tests for ',trim(informat),'_dbase'

   ! Use a factory to create different flavours of database objects; type depends on user input
   call db_factory%init(informat)
   db => db_factory%create_dbase(1,1)

   write(0,*) '   Testing import and export:'

   ! Open the input and output databases
   rc = db%open(infile,"w",npools=1)

   ! Construct a dbase_view object (containing all column types and hdr and body aligned tables)
   call generate_sample_view(in_view)

   ! Import the dbase_view into the dbase
   rc = db%import(in_view, poolno=1)

   ! Export the dbase_view from the dbase
   rc = db%export(out_view, poolno=1)

   ! Compare the input and the output to check that they are identical
   same = (out_view == in_view)
   if(.not.same) llfail = .true.

   if(llfail)then
      write(0,*) 'Test FAIL: Output dbase_view from %export() differs from the input to %import()'
      write(0,*) 'Input view:'
      call in_view%print_summary()
      write(0,*) 'Output view:'
      call out_view%print_summary()
      call ifsobs_abort()
   endif
 
   write(0,*) '      PASSED: Output view from %export() is identical to input view given to %import()'

   ! Tidy up
   rc = db%close(save=.true.)
   call db%destroy()
   call db_factory%final()
   call in_view%destroy()
   call out_view%destroy()

contains

   subroutine parse_user_arguments(infile,informat)
      implicit none
      character(len=strlen),intent(out)       :: infile
      character(len=strlen),intent(out)       :: informat
      character(len=strlen)                   :: arg
      integer(kind=jpin)                      :: i,nargs

      nargs = command_argument_count()
      if(nargs /= 4)then
          write(0,*) 'Usage : test_dbase -i <input_dbase> -f <dbase format>', nargs
          call ifsobs_abort()
      endif

      do i=1,nargs
          call get_command_argument((i*2)-1, arg)
          select case(trim(arg))
              case("-i")
                  call get_command_argument((i*2),infile)
              case("-f")
                  call get_command_argument((i*2),informat)
          end select
      enddo

   end subroutine parse_user_arguments

   subroutine generate_sample_view(myview)
      use dbase_view_mod
      implicit none
      type(dbase_view), intent(inout)   :: myview
      integer(kind=jpin), parameter     :: ncols = 6
      character(len=strlen)             :: colnames(ncols)
      integer(kind=jpin)                :: rc

      myview%view_name = ""
      myview%primary_key = "seqno@hdr"

      ! Setup some columns
      colnames(1) = "seqno@hdr"
      colnames(2) = "lat@hdr"
      colnames(3) = "lon@hdr"
      colnames(4) = "statid@hdr"
      colnames(5) = "obsvalue@body"
      colnames(6) = "datum_status@body"

      rc = myview%set_colnames(colnames)
      rc = myview%set_coltypes((/ODB_TYPE_INT,ODB_TYPE_DOUBLE,ODB_TYPE_DOUBLE,ODB_TYPE_STR,ODB_TYPE_DOUBLE,ODB_TYPE_BITFIELD/))

      ! Set number of rows
      rc = myview%set_nrows(4)

      ! Generate a sample with 0:ncols instead of 1:ncols
      deallocate(myview%data)
      allocate(myview%data(myview%nrows,0:myview%ncols))
      myview%data(:,0) = 0.0_jprl

      ! Fill with missing values
      call myview%fill_mdi()

      ! Put some dummy data into the view
      myview%data(:,1) = (/1_jprl,1_jprl,2_jprl,2_jprl/)                 ! seqno@hdr
      myview%data(:,2) = (/51.0_jprl,51.0_jprl,-23.7_jprl,-23.7_jprl/)   ! lat@hdr
      myview%data(:,3) = (/-4.1_jprl,-4.1_jprl,95.2_jprl,95.2_jprl/)     ! lon@hdr
      myview%data(:,4) = transfer((/"abcdefgh","abcdefgh","hello   ","hello   "/),myview%data(:,6))  ! statid@hdr
      myview%data(:,5) = (/283.2_jprl,223.1_jprl,291.3_jprl,255.4_jprl/) ! obsvalue@body
      myview%data(:,6) = (/1_jprl,3_jprl,3_jprl,1_jprl/)                 ! datum_status@body

      ! Set some bitfield info
      myview%columns(6)%bitfield_meta%name = "datum_status@body"
      allocate(myview%columns(6)%bitfield_meta%members(5))
      myview%columns(6)%bitfield_meta%members(1)%bitname = "active"
      myview%columns(6)%bitfield_meta%members(1)%nbits  = 1
      myview%columns(6)%bitfield_meta%members(2)%bitname = "passive"
      myview%columns(6)%bitfield_meta%members(2)%nbits  = 1
      myview%columns(6)%bitfield_meta%members(3)%bitname = "rejected"
      myview%columns(6)%bitfield_meta%members(3)%nbits  = 1
      myview%columns(6)%bitfield_meta%members(4)%bitname = "blacklisted"
      myview%columns(6)%bitfield_meta%members(4)%nbits  = 1
      myview%columns(6)%bitfield_meta%members(5)%bitname = "use_emiskf_only"
      myview%columns(6)%bitfield_meta%members(5)%nbits  = 1

   end subroutine generate_sample_view

end program main
