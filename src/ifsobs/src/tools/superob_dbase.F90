program superob_dbase
   !! A tool to superob ("spatial average") data from requested columns of a database.
   !!
   !! Usage:
   !!     superob_dbase -i <input_dbase> -o <output_dbase> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii -inp <npools input db> -outp <npools output db> -g <grid_name> {OPTIONAL -d <partition method> -r <root_table>}'
   !!
   !! Example:
   !!     superob_dbase -i iasi.odb -o iasi_{poolno}.odb -f1 odb2 -f2 odb2 -inp 1 -outp 24 -g TL511
   !!
  
   use dbase_view_mod
   use dbase_factory_mod
   use superob_dbase_mod
   use yomhook   ,only : lhook, dr_hook
   use ll_mod
   use mpl_module
   use ifsobs_abort_mod
 
   implicit none
  
   integer(kind=jpin)                :: rc
   character(len=strlen)             :: infile,outfile
   character(len=strlen)             :: informat,outformat
   character(len=strlen)             :: root
   character(len=strlen)             :: out_grid
   type(ll)                          :: cols_to_superob
   type(ll_node),pointer             :: this_node
   type(ll_it)                       :: iterator
   type(dbase_factory)               :: db_factory
   class(dbase), pointer             :: in_dbase => null()
   class(dbase), pointer             :: out_dbase => null()
   type(dbase_view)                  :: local_out_view
   integer(kind=jpin)                :: in_npools
   integer(kind=jpin)                :: partition_method
   integer(kind=jpin)                :: nproc, procid
   integer(kind=jpin)                :: nrows_tot
   character(len=strlen),allocatable :: cols_to_average(:)
   character(len=strlen)             :: sql
   integer(kind=jpin)                :: i
   real(kind=jprl)                   :: zhook

   call dr_hook('superob_dbase',0,zhook)

   call mpl_init()
   nproc  = mpl_nproc()
   procid = mpl_myrank()
  
   ! Parse command line arguments
   call parse_user_arguments(sql,infile,outfile,informat,outformat,in_npools,out_grid,partition_method,root,cols_to_superob)
   if(procid==1)then
      write(0,*) 'SQL viewname : ',trim(sql)
      write(0,*) 'Input file:    ',trim(infile)
      write(0,*) 'Output file:   ',trim(outfile)
      write(0,*) 'Input npools:  ',in_npools
      write(0,*) 'Grid:          ',trim(out_grid)
      write(0,*) 'Partition method :',partition_method
      write(0,*) 'Superobbing columns : '
      iterator = cols_to_superob%begin()
      do while(iterator%has_next())
         this_node => iterator%next()
         write(0,*) '      :: ',trim(this_node%key)
      enddo
   endif
  

   ! Fill column names from list into array
   allocate(cols_to_average(cols_to_superob%n))
   iterator = cols_to_superob%begin()
   i = 1
   do while(iterator%has_next())
         this_node => iterator%next()
         cols_to_average(i) = trim(this_node%key)
         i = i + 1
   enddo

   ! Use a factory to create different flavours of database objects; type depends on user input
   call db_factory%init(informat)
   in_dbase => db_factory%create_dbase(nproc,procid)
  
   call db_factory%init(outformat)
   out_dbase => db_factory%create_dbase(nproc,procid)
   
   ! Open the input and output databases
   rc = in_dbase%open(infile,"r",npools=in_npools)
   rc = out_dbase%open(outfile,"new",npools=nproc)
  

   ! Superob the data; returning an array of views for grid boxes owned by this PE 
   rc = superob(in_dbase,sql,cols_to_average,partition_method,local_out_view)
  
   nrows_tot = out_dbase%import(local_out_view,poolno=procid)

   ! Close both databases
   rc = in_dbase%close()
   rc = out_dbase%close()
  
   write(0,*) 'Processing complete - ',nrows_tot, 'rows of data written by MPI-task :',procid
  
   ! Tidy up
   call in_dbase%destroy()
   call out_dbase%destroy()
   call db_factory%final()
   call cols_to_superob%destroy()

   if(allocated(cols_to_average)) deallocate(cols_to_average)

   call dr_hook('superob_dbase',1,zhook)
   call mpl_end()
   

contains

   subroutine parse_user_arguments(sql,infile,outfile,informat,outformat,in_npools,out_grid,partition_method,root,cols_to_superob)
      implicit none
      character(len=strlen),intent(out)       :: sql
      character(len=strlen),intent(out)       :: infile,outfile
      character(len=strlen),intent(out)       :: informat,outformat
      integer(kind=jpin),intent(out)          :: in_npools
      character(len=strlen), intent(out)      :: out_grid
      integer(kind=jpin),intent(out)          :: partition_method
      character(len=strlen), intent(out)      :: root
      type(ll), intent(out)                   :: cols_to_superob
      character(len=strlen)                   :: npools_str
      character(len=strlen)                   :: part_method_str
      character(len=strlen)                   :: arg
      integer(kind=jpin)                      :: i,nargs
      character(len=strlen)                   :: colname
  
      nargs = command_argument_count()
      if((nargs <8))then
          write(0,*) 'Usage : superob_dbase -q <sql_file_name> -i <input_dbase> -o <output_dbase> -k <column_to_superob> -k <column_to_superob> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii -inp <npools> -f <grid> {OPTIONAL -np <npools> -r <root_table>}'
          call ifsobs_abort()
      endif
  
      in_npools  = 0    ! Default value (overridden if supplied by user)
      root = ""            ! Default not specified
      part_method_str = "" ! Default not specified
  
      do i=1,nargs
          call get_command_argument((i*2)-1, arg)
          select case(trim(arg))
              case("-q")
                  call get_command_argument((i*2),sql)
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
              case("-g")
                  call get_command_argument((i*2),out_grid)
              case("-d")
                  call get_command_argument((i*2),part_method_str)
              case("-k")
                  call get_command_argument((i*2),colname)
                  call cols_to_superob%append(colname,1)
              case("-r")
                  call get_command_argument((i*2),root)
          end select
      enddo
 
      if(in_npools == 0)then
          write(0,*) "Error: please specify number of input and output pools using -inp and -outp"
          call ifsobs_abort()
      endif

      if(cols_to_superob%n == 0)then
          write(0,*) "Error: please specify which columns you want to superob using -k <colname@table>"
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

end program superob_dbase
