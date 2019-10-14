program partition_dbase
   !! A tool to partition, or re-partition a database.
   !!  e.g. can be used to split a file n times.
   !!
   !! Usage:
   !!     partition_dbase -i <input_dbase> -o <output_dbase> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii -inp <npools input db> -outp <npools output db> {OPTIONAL -d <partition method> -r <root_table>}'
   !!
   !! Example:
   !!     partition_dbase -i iasi.odb -o iasi_{poolno}.odb -f1 odb2 -f2 odb2 -inp 1 -outp 24
   !!
  
   use dbase_view_mod
   use dbase_factory_mod
   use partition_dbase_mod
   use ifsobs_abort_mod 
   use mpl_module
  
   implicit none
  
   integer(kind=jpin)                :: rc
   character(len=strlen)             :: infile,outfile
   character(len=strlen)             :: informat,outformat
   character(len=strlen)             :: root
   type(dbase_factory)               :: db_factory
   class(dbase), pointer             :: in_dbase => null()
   class(dbase), pointer             :: out_dbase => null()
   integer(kind=jpin)                :: in_npools, out_npools
   integer(kind=jpin)                :: partition_method
   integer(kind=jpin)                :: nproc, procid
   integer(kind=jpin)                :: nrows_tot
  
   call mpl_init()
   nproc  = mpl_nproc()
   procid = mpl_myrank()
  
   ! Parse command line arguments
   call parse_user_arguments(infile,outfile,informat,outformat,in_npools,out_npools,partition_method,root)
  
   ! Use a factory to create different flavours of database objects; type depends on user input
   call db_factory%init(informat)
   in_dbase => db_factory%create_dbase(nproc,procid)
  
   call db_factory%init(outformat)
   out_dbase => db_factory%create_dbase(nproc,procid)

   ! Open the input and output databases
   if(in_npools == INT_MDI) rc = in_dbase%open(infile,"r")
   if(in_npools /= INT_MDI) rc = in_dbase%open(infile,"r",npools=in_npools)
   rc = out_dbase%open(outfile,"new",npools=out_npools)

   if(procid==1)then
      write(0,*) 'Input file: ',trim(infile)
      write(0,*) 'Output file: ',trim(outfile)
      write(0,*) 'Input npools: ',in_dbase%npools
      write(0,*) 'Output npools: ',out_dbase%npools
      write(0,*) 'Partition method :',partition_method
   endif

   ! Copy the data from the input database into the output database, 
   ! repartitioning as required.
   nrows_tot = repartition_dbase(in_dbase,out_dbase,partition_method)

   ! Close both databases
   rc = in_dbase%close()
   rc = out_dbase%close()
  
   write(0,*) 'Processing complete - ',nrows_tot, 'rows of data written by MPI-task :',procid
  
   ! Tidy up
   call in_dbase%destroy()
   call out_dbase%destroy()
   call db_factory%final()
  
   call mpl_end()

contains

   subroutine parse_user_arguments(infile,outfile,informat,outformat,in_npools,out_npools,partition_method,root)
      implicit none
      character(len=strlen),intent(out)       :: infile,outfile
      character(len=strlen),intent(out)       :: informat,outformat
      integer(kind=jpin),intent(out)          :: in_npools, out_npools
      integer(kind=jpin),intent(out)          :: partition_method
      character(len=strlen), intent(out)      :: root
      character(len=strlen)                   :: npools_str
      character(len=strlen)                   :: part_method_str
      character(len=strlen)                   :: arg
      integer(kind=jpin)                      :: i,nargs
  
      nargs = command_argument_count()
      if((nargs /= 6).and.(nargs /= 8).and.(nargs /= 10).and.(nargs /= 12))then
          write(0,*) 'Usage : partition_dbase -i <input_dbase> -o <output_dbase> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii -inp <npools> -outp <npools> {OPTIONAL -np <npools> -r <root_table>}'
          call ifsobs_abort()
      endif
  
      in_npools  = INT_MDI ! Default value (overridden if supplied by user)
      out_npools = INT_MDI
      root = ""            ! Default not specified
      part_method_str = "" ! Default not specified
  
      do i=1,nargs
          call get_command_argument((i*2)-1, arg)
          select case(trim(arg))
              case("-i")
                  call get_command_argument((i*2),infile)
              case("-o")
                  call get_command_argument((i*2),outfile)
              case("-f1")
                  call get_command_argument((i*2),informat)
              case("-f2")
                  call get_command_argument((i*2),outformat)
              case("-inp")
                  call get_command_argument((i*2),npools_str)
                  read(npools_str,'(i6)') in_npools
              case("-outp")
                  call get_command_argument((i*2),npools_str)
                  read(npools_str,'(i6)') out_npools
              case("-d")
                  call get_command_argument((i*2),part_method_str)
              case("-r")
                  call get_command_argument((i*2),root)
          end select
      enddo
 
      if(out_npools == INT_MDI)then
          write(0,*) "Error: please specify number of input and output pools using -inp and -outp"
          call ifsobs_abort()
      endif
 
      select case(trim(part_method_str))
          case("roundrobin","round-robin")
             partition_method = IFSOBS_PARTITION_ROUND_ROBIN
          case("regularll","regll")
             partition_method = 2
          case default
             partition_method = IFSOBS_PARTITION_ROUND_ROBIN
      end select
  
   end subroutine parse_user_arguments

end program partition_dbase
