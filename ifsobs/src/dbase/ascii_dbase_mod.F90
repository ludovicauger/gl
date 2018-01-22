module ascii_dbase_mod

    use dbase_kinds_mod
    use dbase_mod       ! Abstract class definition
    use dbase_view_mod
    use ifsobs_abort_mod
    use yomhook   ,only : lhook, dr_hook

    implicit none
    private

    type, extends(dbase)    ::  ascii_dbase
        integer(kind=jpin)                 :: nrows_in_file = 0
        integer(kind=jpin)                 :: ncols_in_file = 0
    contains
        procedure, pass(this)              :: open   => ascii_open
        procedure, pass(this)              :: close  => ascii_close
        procedure, pass(this)              :: export => ascii_export
        procedure, pass(this)              :: import => ascii_import
        procedure, pass(this)              :: select => ascii_select
        procedure, pass(this)              :: put    => ascii_put
        procedure, private                 :: count_nrows
        procedure, private                 :: extract_schema
        procedure, private                 :: count_ncols
        procedure, private                 :: extract_colname
        procedure, private                 :: extract_coltype
        procedure, private                 :: extract_coltable
        procedure, private                 :: count_bitfield_members
        procedure, private                 :: extract_ith_bitfield_member
        procedure, private                 :: serialise_schema
        procedure, pass(this)              :: destroy => ascii_destroy
    end type ascii_dbase

    public  :: ascii_dbase

contains
    function ascii_open(this,filename,rw,npools) result(rc)
        implicit none
        class(ascii_dbase), intent(inout)           :: this
        character(len=*), intent(in)                :: filename
        character(len=*), intent(in)                :: rw
        integer(kind=jpin), intent(in), optional    :: npools
        integer(kind=jpin)                          :: rc

        this%filename = trim(filename)
        
        call this%setup_pe_info()
        call this%setup_partition_info(npools)

        if(this%handle /= ODB_INT_MDI)then
            write(0,*) 'Error in ascii_dbase_mod : %open - User error: requesting to open an ascii file, when another file has already been associated with this ascii_dbase object.'
            write(0,*) '  File already open:  ',trim(this%filename)
            write(0,*) '  File requested to be opened : ',trim(filename)
            call ifsobs_abort()
        endif

        select case(rw(1:1))
            case("r","R")
                this%readonly = .true.
            case("w","W","n","N")
                this%readonly = .false.
        end select

        this%inuse = .true.
        call this%calc_local_poolids()

        rc = 0  ! TODO: provide a meaningful return code

    end function ascii_open

    function ascii_close(this, save) result(rc)
        implicit none
        class(ascii_dbase), intent(inout)  :: this
        logical, intent(in), optional      :: save
        integer(kind=jpin)                 :: rc

        this%filename = ""
        this%handle   = ODB_INT_MDI 

        this%inuse    = .false.
        rc = 0      ! TODO provide a meaningful return code

    end function ascii_close



    function ascii_import(this,view,poolno) result(rc)
        implicit none
        
        class(ascii_dbase), intent(inout)       :: this
        class(abstract_dbase_view), intent(in)  :: view
        integer(kind=jpin), intent(in),optional :: poolno
        integer(kind=jpin)                      :: rc
        integer(kind=jpin)                      :: ipartition
        integer(kind=jpin)                      :: i,j
        character(len=strlen)                   :: actual_filename
        character(len=1)                        :: delimiter
        character(len=strlen)                   :: value
        real(kind=jprl)                         :: zhook_handle

        if (lhook) call dr_hook('ascii_dbase: import',0,zhook_handle)
        
        delimiter = " "

        if(.not.this%inuse)then
            write(0,*) 'ERROR : ascii_dbase_mod  %import : User error attempting to %import a view to an ascii file which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %import.'
            call ifsobs_abort()
        endif

        if(this%readonly)then
            write(0,*) 'ascii_dbase_mod %import. User error : Requesting to write data to ascii file (',trim(this%filename),')that was opened in READONLY mode - please check your code.'
            call ifsobs_abort()
        endif

        ipartition = 1
        if(present(poolno)) ipartition = poolno

        if(ipartition > this%npools)then
           write(0,*) "ERROR : ascii_dbase % import"
           write(0,*) "        Requested pool      : ",ipartition
           write(0,*) "        N pools in dbase    : ",this%npools
           call ifsobs_abort()
        endif

        actual_filename = this%partition_info%filenames(ipartition)

        ! Open the file
        open(newunit=this%handle,file=trim(actual_filename),iostat=rc,access="stream",status="replace")
        if(rc /= 0)then
            write(0,*) 'ascii_dase_mod: open - Error opening ascii file : ',trim(this%filename), ' iostat return code: ',rc
            call ifsobs_abort()
        endif
        
        ! Write the ascii header
        call this%serialise_schema(view)
        
        ! Write the ascii data
        do i=1,view%nrows
            do j=1,view%ncols
                value = ""
                if(view%columns(j)%data_type == ODB_TYPE_STR)then
                    if(j /= 1) write(this%handle) delimiter
                    value = transfer(view%data(i,j),value(1:jprl))
                    write(this%handle) value(1:jprl)
                else
                    write(value,*) view%data(i,j)
                    write(this%handle) trim(value)
                endif
            enddo
            write(this%handle) new_line('x')
        enddo

        ! Close the file
        close(this%handle,iostat=rc)

        rc = view%nrows

        if (lhook) call dr_hook('ascii_dbase: import',1,zhook_handle)

    end function ascii_import

    function ascii_select(this,viewname,view,poolno,params_ll) result(rc)
        implicit none
        class(ascii_dbase),intent(inout)              :: this
        character(len=*), intent(in)                  :: viewname
        class(abstract_dbase_view), intent(out)       :: view
        integer(kind=jpin), intent(in), OPTIONAL      :: poolno
        class(ll),intent(in),OPTIONAL                 :: params_ll ! linked list of key value pairs for parameterised variables
        integer(kind=jpin)                            :: rc

        write(0,*) 'NOT IMPLEMENTED : ascii_select'

        rc = 1

    end function ascii_select

    function ascii_put(this,view,poolno) result(rc)
        class(ascii_dbase),intent(inout)              :: this
        class(abstract_dbase_view),intent(inout)      :: view
        integer(kind=jpin), intent(in),OPTIONAL       :: poolno
        integer(kind=jpin)                            :: rc
        
        write(0,*) 'NOT IMPLEMENTED : ascii_dbase%put'
        rc = 1

    end function ascii_put


    subroutine serialise_schema(this,view)
        implicit none

        class(ascii_dbase), intent(inout)      :: this
        class(abstract_dbase_view), intent(in) :: view
        character(len=strlen)                  :: type_str
        character(len=strlen)                  :: nbits_str
        character(len=1)                       :: delimiter,appendage
        integer(kind=jpin)                     :: i,j
        integer(kind=jpin)                     :: nmembers
        real(kind=jprl)                        :: zhook_handle

        if (lhook) call dr_hook('ascii_dbase: serialise_schema',0,zhook_handle)

        delimiter = " "

        do i=1,view%ncols
            
            ! Column name (including delimiter here so no risk of trim removing it again)
            if(i==1)then
                write(this%handle) trim(view%columns(i)%name)//":"
            else
                write(this%handle) delimiter//trim(view%columns(i)%name)//":"
            endif
            
            ! Column type
            select case(view%columns(i)%data_type)
                case(ODB_TYPE_INT)
                    type_str = "integer"
                case(ODB_TYPE_REAL)
                    type_str = "real"
                case(ODB_TYPE_DOUBLE)
                    type_str = "double"
                case(ODB_TYPE_STR)
                    type_str = "string"
                case(ODB_TYPE_YYYYMMDD)
                    type_str = "yyyymmdd"
                case(ODB_TYPE_HHMMSS)
                    type_str = "hhmmss"
                case(ODB_TYPE_BITFIELD)
                    type_str = "Bitfield"
                case(ODB_TYPE_LINKOFF)
                    type_str = "linkoffset_t"       ! Used odb1 names here as link types only apply to odb1
                case(ODB_TYPE_LINKLEN)
                    type_str = "linklen_t"          ! Used odb1 names here as link types only apply to odb1
                case default
                    write(0,*) 'Error: unrecognised type for column ',trim(view%columns(i)%name)," : ",view%columns(i)%data_type
                    call ifsobs_abort()
            end select


            write(this%handle) trim(type_str)

            ! Bitfield-specific stuff
            if(view%columns(i)%data_type == ODB_TYPE_BITFIELD)then
                write(this%handle) "["

                nbits_str = ""
                nmembers = size(view%columns(i)%bitfield_meta%members)
                do j=1,nmembers
                    if(view%columns(i)%bitfield_meta%members(j)%nbits < 10)then
                        write(nbits_str,"(I1)") view%columns(i)%bitfield_meta%members(j)%nbits
                    else
                        write(nbits_str,"(I2)") view%columns(i)%bitfield_meta%members(j)%nbits
                    endif

                    if(j<nmembers)then
                        appendage = ";"
                    else
                        appendage = ""
                    endif

                    write(this%handle) trim(view%columns(i)%bitfield_meta%members(j)%bitname)//":"//trim(nbits_str)//trim(appendage)
                enddo

                write(this%handle) "]"
            endif
            
        enddo
        write(this%handle) new_line('x')  ! New line at end of header

        if (lhook) call dr_hook('ascii_dbase: serialise_schema',1,zhook_handle)

    end subroutine serialise_schema

    function ascii_export(this,view,poolno,root) result(rc)
        implicit none

        class(ascii_dbase), intent(inout)           :: this
        class(abstract_dbase_view), intent(inout)   :: view
        integer(kind=jpin), intent(in),optional     :: poolno
        character(len=*),intent(in),optional        :: root    ! dummy
        integer(kind=jpin)                          :: rc
        integer(kind=jpin)                          :: ipartition
        integer(kind=jpin)                          :: i, istart, irow, icol, ilen, jlen
        character(len=vlong_strlen)                 :: line_str
        character(len=strlen)                       :: colval_str
        character(len=strlen)                       :: actual_filename
        character(len=1)                            :: delimiter
        character(len=strlen)                       :: file_status
        real(kind=jprl)                             :: colval_real

        if(.not.this%inuse)then
            write(0,*) 'ERROR : ascii_dbase_mod  %export : User error attempting to %export a view from an ascii file which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %export.'
            call ifsobs_abort()
        endif

        ipartition = 1
        if(present(poolno)) ipartition = poolno

        if(ipartition > this%npools)then
           write(0,*) "ERROR : ascii_dbase % export"
           write(0,*) "        Requested pool      : ",ipartition
           write(0,*) "        N pools in dbase    : ",this%npools
           call ifsobs_abort()
        endif

        actual_filename = this%partition_info%filenames(ipartition)

        ! Open the file
        file_status = "unknown"
        if(this%readonly) file_status = "old"
        open(newunit=this%handle,file=trim(actual_filename),status=trim(file_status),iostat=rc)
        if(rc /= 0)then
            write(0,*) 'ascii_dase_mod: open - Error opening ascii file : ',trim(this%filename), ' iostat return code: ',rc
            call ifsobs_abort()
        endif

        ! Count the number of rows
        this%nrows_in_file = this%count_nrows()
        view%nrows = this%nrows_in_file

        ! Extract column info from ascii file header
        call this%extract_schema(view)

        ! Fill the data array
        allocate(view%data(view%nrows,0:view%ncols))
        view%data(:,0) = 0.0_jprl                    ! initialize the 0th column
        
        delimiter = " "

        colval_str = ""
        line_str   = ""

        do irow = 1, view%nrows

            ! Read line from file into string
            read(this%handle,'(a)',iostat=rc) line_str
            if(rc /= 0)then
                write(0,*) 'Error in ascii_interface:export reading data from text file : ',trim(actual_filename),' iostat error code = ',rc
                call ifsobs_abort()
            endif
            
            ! Extract the data for each column from the line string (with special treatment for strings)
            icol = 0
            istart = 0
            i = -1
            ilen = len_trim(line_str) + 1
            do while(i /= 0)
                i = index(line_str(istart+1:ilen)," ")
                colval_str = line_str(istart+1:istart+i)
                istart = istart + i
                if(i>1)then  ! Here is some column data
                    icol = icol + 1
                    if(icol <= view%ncols)then
                        select case(view%columns(icol)%data_type)
                            case(ODB_TYPE_STR)
                                view%data(irow,icol) = transfer(colval_str(1:jprl),view%data(irow,icol))
                            case default
                                jlen = len_trim(colval_str)
                                read(colval_str(1:jlen),*) colval_real
                                view%data(irow,icol) = colval_real
                        end select
                    endif
                endif
            enddo        

        enddo

        ! Close the file
        close(this%handle,iostat=rc)

        view%primary_key = this%primary_key

        rc = this%nrows_in_file

    end function ascii_export


    function count_nrows(this) result(nrows)
        implicit none
        class(ascii_dbase), intent(inout)           :: this
        character(len=long_strlen)                  :: tmp
        integer(kind=jpin)                          :: nrows
        integer(kind=jpin)                          :: rc

        ! If file not already open, then open it
        if(this%handle == -1) open(newunit=this%handle,file=trim(this%filename))

        nrows = 0
        do
            read(this%handle,'(a)',iostat=rc) tmp
            if(rc /= 0) exit
            nrows = nrows + 1
        enddo

        if(trim(tmp) == "") nrows = nrows - 1

        nrows = nrows - 1 ! Since first row must be header...

        rewind(this%handle)

    end function count_nrows

    subroutine extract_schema(this,view)
        implicit none
        class(ascii_dbase), intent(inout)         :: this
        class(abstract_dbase_view), intent(inout) :: view
        character(len=vlong_strlen)               :: line
        integer(kind=jpin)                        :: i,istart,icol,j,n
        integer(kind=jpin)                        :: ncols
        character(len=1)                          :: delimiter 
        character(len=strlen)                     :: column_desc, colname, coltype, coltable

        rewind(this%handle)

        ! Read the header line (which contains all of the column schema info)        
        read(this%handle,'(A)') line

        ! Count how many columns there are
        ncols = this%count_ncols(line)

        view%ncols = ncols
        allocate(view%columns(ncols))
        
        ! Parse the header line
        istart = 0
        delimiter = " "

        i=-1
        icol = 0

        do while(i /= 0)
             ! Find next occurence of delimiter
             i = index(line(istart+1:),delimiter)

             if(i>1)then     ! Avoid issues with multiple spaces etc

                icol = icol + 1

                ! Extract column description
                column_desc = line(istart+1:istart+i-1)

                ! Extract column name from description
                colname = this%extract_colname(column_desc)
                view%columns(icol)%name = trim(colname)

                ! Extarct column table from description
                coltable = this%extract_coltable(column_desc)
                view%columns(icol)%table = trim(coltable)

                ! Extract column type from description
                coltype = this%extract_coltype(column_desc)
                select case(coltype)
                    case('integer','INTEGER','pk1int','PK1INT')
                        view%columns(icol)%data_type = ODB_TYPE_INT
                    case('real','REAL')
                        view%columns(icol)%data_type = ODB_TYPE_REAL
                    case('double','DOUBLE','pk9real','PK9REAL')
                        view%columns(icol)%data_type = ODB_TYPE_DOUBLE
                    case('string','STRING')
                        view%columns(icol)%data_type = ODB_TYPE_STR
                    case('Bitfield','bitfield','BITFIELD')
                        view%columns(icol)%data_type = ODB_TYPE_BITFIELD
                    case('yyyymmdd','YYYYMMDD')
                        view%columns(icol)%data_type = ODB_TYPE_YYYYMMDD
                    case('hhmmss','HHMMSS')
                        view%columns(icol)%data_type = ODB_TYPE_HHMMSS
                end select

                ! If a bitfield column, then extract bitfield member info
                if(view%columns(icol)%data_type == ODB_TYPE_BITFIELD)then
                    view%columns(icol)%bitfield_meta%name = trim(colname)

                    n = this%count_bitfield_members(column_desc)
                    allocate(view%columns(icol)%bitfield_meta%members(n))

                    do j=1,n
                        view%columns(icol)%bitfield_meta%members(j) = this%extract_ith_bitfield_member(column_desc,j)
                    enddo

                endif
             endif
             istart = istart + i
        enddo

        ! Set up other required info for columns
        call view%postproc_columns()

    end subroutine extract_schema

    function count_ncols(this,header_line) result(ncols)

        implicit none

        class(ascii_dbase), intent(inout)      :: this
        character(len=*), intent(in)           :: header_line
        integer(kind=jpin)                     :: ncols
        integer(kind=jpin)                     :: i,istart

        istart = 0
        i = -1
        ncols = 0
        do while(i /= 0)
            i = index(header_line(istart+1:)," ")
            istart = istart + i
            if(i>1) ncols = ncols + 1
        enddo        
    end function count_ncols

    function extract_colname(this,col_desc) result(colname)

        implicit none

        class(ascii_dbase), intent(inout)      :: this
        character(len=*), intent(in)           :: col_desc
        character(len=strlen)                  :: colname
        integer(kind=jpin)                     :: i
        
        i = index(col_desc,":")
        colname = col_desc(1:i-1)


    end function extract_colname

    function extract_coltype(this,col_desc) result(coltype)

        implicit none
        class(ascii_dbase), intent(inout)      :: this
        character(len=*), intent(in)           :: col_desc
        character(len=strlen)                  :: coltype
        integer(kind=jpin)                     :: i,i2

        i  = index(col_desc,":")
        i2 = index(col_desc,"[")

        if(i2 /= 0)then
            coltype = col_desc(i+1:i2-1)
        else
            coltype = trim(col_desc(i+1:))
        endif

    end function extract_coltype


    function extract_coltable(this,col_desc) result(coltable)

        implicit none
        class(ascii_dbase), intent(inout)      :: this
        character(len=*), intent(in)           :: col_desc
        character(len=strlen)                  :: coltable
        integer(kind=jpin)                     :: i,i2

        i  = index(col_desc,"@")
        i2 = index(col_desc,":")

        coltable = col_desc(i+1:i2-1)

    end function extract_coltable

    function extract_ith_bitfield_member(this,col_desc,i) result(mybit)

        implicit none

        class(ascii_dbase), intent(inout)   :: this
        character(len=*), intent(in)        :: col_desc
        integer(kind=jpin), intent(in)      :: i
        integer(kind=jpin)                  :: j,j2,j3,ibit
        integer(kind=jpin)                  :: nbits
        type(bit)                           :: mybit

        ! Forward to beginning of bitfield definition
        j = index(col_desc,"[")

        ! Forward to requested (i-th) member
        do ibit=1,i-1
            j2 = index(col_desc(j:),";")
            j = j + j2

            if(ibit == i-1) j = j -1
        enddo

        j2 = index(col_desc(j:),":")

        mybit%bitname = col_desc(j+1:j+j2-2)

        j3 = index(col_desc(j+j2:),";")

        if(j3 /= 0)then
            read(col_desc(j+j2:j+j2+j3-2),'(i4)') nbits
            mybit%nbits = nbits
        else
            j3 = index(col_desc(j+j2:),"]")
            read(col_desc(j+j2:j+j2+j3-2),'(i4)') nbits
            mybit%nbits = nbits
        endif

    end function extract_ith_bitfield_member


    function count_bitfield_members(this,col_desc) result(n)

        implicit none

        class(ascii_dbase), intent(inout)   :: this
        character(len=*), intent(in)        :: col_desc
        character(len=strlen)               :: coltype
        integer(kind=jpin)                  :: n
        integer(kind=jpin)                  :: i,i2

        coltype = this%extract_coltype(col_desc)

        if((trim(coltype) /= "Bitfield").and.(trim(coltype) /= "bitfield").and.(trim(coltype) /= "BITFIELD"))then
            write(0,*) "Error (count_bitfield_members)    :: Coding error - the column info passed in was not for a bitfield! "
            write(0,*) "Actual type of column passed in = ",trim(coltype)
            call ifsobs_abort()
        endif

        ! Forward to beginning of bitfield definition
        i = index(col_desc,"[")

        ! Count the bitfield members using the ":" delimiter
        n  = 0
        i2 = -1
        do
            i2 = index(col_desc(i:),":")
            if(i2 == 0) exit
            i = i + i2
            n = n + 1
        enddo

    end function count_bitfield_members

    subroutine ascii_destroy(this)
        class(ascii_dbase), intent(inout)                    :: this

        if(allocated(this%local_pool_ids))  deallocate(this%local_pool_ids)
        if(allocated(this%global_pool_map)) deallocate(this%global_pool_map)

        if(this%handle /= ODB_INT_MDI) close(this%handle)
        this%handle        = ODB_INT_MDI
        this%nrows_in_file = 0
        this%ncols_in_file = 0
        this%filename      = ""
        this%npools        = 1
        this%nlocal_pools  = 1

        call this%partition_info%finalize()

    end subroutine ascii_destroy

end module ascii_dbase_mod

