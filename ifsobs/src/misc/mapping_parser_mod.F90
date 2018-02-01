module mapping_parser_mod
    use dbase_kinds_mod
    use ifsobs_abort_mod
    use ll_mod

    implicit none

contains    

    subroutine mapping_tokenizer(mapping_filename,tokens)
        use ascii_file_mod
        implicit none
        character(len=*), intent(in)             :: mapping_filename
        type(ascii_file)                         :: mapping_file
        character(len=short_strlen),allocatable  :: tokens(:,:)
        character(len=short_strlen),allocatable  :: tokens_this_line(:)
        character(len=long_strlen)               :: line_str
        logical                                  :: eof
        integer(kind=jpin)                       :: n_content_lines
        integer(kind=jpin)                       :: n_tokens_per_line
        integer(kind=jpin)                       :: i,rc
        logical                                  :: first_line

        eof = .false.

        ! Open the configuration file
        rc = mapping_file%open(mapping_filename)

        ! Count number of content lines in file
        n_content_lines = 0
        n_content_lines = mapping_file%count_lines(comment="#",only_content=.true.)

        ! Advance through file, tokenizing each line and storing in the output array
        first_line = .true.
        i = 1
        do while(.not.eof)
            line_str = mapping_file%readline(comment="#",ignore_leading=.true.,eof=eof)
            if(trim(line_str) /= "")then

                ! Extract tokens from line
                call tokenize(trim(line_str),tokens_this_line)

                ! If first line, need to allocate the output array
                if(first_line)then
                    n_tokens_per_line = size(tokens_this_line)
                    allocate(tokens(n_content_lines,n_tokens_per_line))
                    first_line = .false.
                endif
            
                ! Assert that number of tokens on each line is the same    
                if(size(tokens_this_line) /= size(tokens,dim=2))then
                    write(0,*) 'ABORT: problem with configuration file : ',trim(mapping_filename)
                    write(0,*) '       Number of items on each line must be the same.'
                    write(0,*) '       Expected : ',size(tokens,dim=2),' items'
                    write(0,*) '       But got : ',size(tokens_this_line),' items.'
                    write(0,*) trim(line_str)
                    call ifsobs_abort()
                endif
                
                ! Copy tokens into the output array
                tokens(i,:) = tokens_this_line(:)
                i = i + 1
            endif
        enddo

        ! Close the mapping file
        rc = mapping_file%close()        

    end subroutine mapping_tokenizer


    subroutine tokenize(input_str,tokens)
        implicit none
        character(len=*), intent(in)                                    :: input_str
        character(len=short_strlen), allocatable, intent(out)           :: tokens(:)
        integer(kind=jpin)                                              :: i,n
        character(len=short_strlen)                                     :: next_token
        character(len=long_strlen)                                      :: str

        ! Count the number of tokens in input_str
        n = 1
        str = trim(input_str)
        do
            i = index(str," ")
            if(i/=0)then
                next_token = str(:i-1)
            else
                exit
            endif
            str = trim(adjustl(str(i+1:)))
            if(len_trim(str) == 0) exit
            n = n + 1
        enddo

        allocate(tokens(n))

        ! Extract the tokens into the output array
        n = 1
        str = trim(input_str)
        do
            i = index(str," ")
            if(i/=0)then
                next_token = str(1:i-1)
                tokens(n) = trim(next_token)
            else
                exit
            endif
            str = trim(adjustl(str(i+1:)))
            if(len_trim(str) == 0) exit
            n = n + 1
        enddo
    end subroutine tokenize


    subroutine mappings_lexer(tokens,mappings_ll,required_vars_ll,dims_ll)
        use mappings_mod
        implicit none
        character(len=*), allocatable, target, intent(in) :: tokens(:,:)      ! from user mapping configuration file
        type(ll), intent(out)                             :: mappings_ll      ! tree of mapping objects
        type(ll), intent(out)                             :: required_vars_ll ! list of variables that need extracting from data file
        type(ll), intent(out)                             :: dims_ll          ! list of dimension info
        type(ll)                                          :: columns_ll

        ! Make a list of columns (key = column name, value = column type)
        ! Note : Column data is stored in the first column of the configuration file
        call extract_column_data(tokens(:,1),columns_ll)       

        ! Extract the mappings into a linked list
        call extract_mappings(tokens,columns_ll,mappings_ll,required_vars_ll,dims_ll)

        ! Tidy up
        call columns_ll%destroy()

    end subroutine mappings_lexer


    subroutine extract_mappings(tokens,columns_ll,mappings_ll,required_vars_ll,dims_ll)
        use mappings_mod
        implicit none
        character(len=*), allocatable, intent(in)       :: tokens(:,:)
        type(ll), intent(in)                            :: columns_ll
        type(ll), intent(out)                           :: mappings_ll
        type(ll),intent(out)                            :: required_vars_ll
        type(ll), intent(out)                           :: dims_ll
        type(ll)                                        :: mappings_this_datum
        type(ll_it)                                     :: columns_it
        type(ll_node), pointer                          :: this_col
        integer(kind=jpin)                              :: i,j
        integer(kind=jpin)                              :: n_datum_levels
        integer(kind=jpin)                              :: n_columns
        character(len=short_strlen)                     :: istr
        class(mapping),pointer                          :: this_mapping
        type(autoinc_mapping),target                    :: this_autoinc_mapping
        type(variable_mapping),target                   :: this_variable_mapping
        type(function_mapping),target                   :: this_function_mapping
        type(constant_mapping),target                   :: this_constant_mapping
        character(len=short_strlen)                     :: token
        logical                                         :: is_string
        integer(kind=jpin)                              :: coltype

        ! The configuration file has one column for each datum level (one mapping per column)
        n_datum_levels = size(tokens,dim=2) - 1  ! The first column is column header info
        n_columns = size(tokens,dim=1)

        ! Assert that the dimensions of the token array is consistent with the columns linked list
        if(n_columns /= columns_ll%n)then
            write(0,*) 'ERROR: Something has gone wrong.'
            write(0,*) '       Please check your code.'
            write(0,*) '  columns_ll%n : ',columns_ll%n, '  n_columns = ',n_columns
            call ifsobs_abort()
        endif

        ! Loop through the datum levels
        do i=1,n_datum_levels

            columns_it = columns_ll%begin()
            
            ! Loop through the columns
            do j=1,n_columns

                token = tokens(j,i+1)

                if(.not.columns_it%has_next())then
                    write(0,*) 'ERROR: Something has gone wrong with the columns linked list.'
                    write(0,*) '       Please check your code.'
                    call ifsobs_abort() 
                endif
                this_col => columns_it%next() ! Keep columns linked list in step with the tokens

                ! Determine mapping type for this column
                select case (token(1:1))

                    case("$")
                        this_autoinc_mapping = parse_autoinc_mapping(trim(token))
                        this_mapping => this_autoinc_mapping

                    case("<")
                        this_variable_mapping = parse_variable_mapping(trim(token),dims_ll)
                        this_mapping => this_variable_mapping

                        ! Append to list of required variables (if not already there)
                        if(.not.required_vars_ll%has_key(trim(this_variable_mapping%varname)))then
                            call required_vars_ll%append(trim(this_variable_mapping%varname),0)
                        endif

                    case("f")
                        call parse_function_mapping(trim(token),required_vars_ll,dims_ll,this_function_mapping)
                        this_mapping => this_function_mapping

                    case default ! Constant mapping
                        ! Find out if string
                        is_string = .false.
                        call this_col%get(coltype)
                        if(coltype == ODB_TYPE_STR) is_string = .true.
                        this_constant_mapping = parse_constant_mapping(trim(token),is_string)

                        this_mapping => this_constant_mapping

                end select

                ! Store column name and type associated with this mapping
                this_mapping%colname = trim(this_col%key)  ! column name stored in cols_ll %key
                call this_col%get(this_mapping%coltype)    ! column type stored in cols_ll %value 

                select type(this_mapping)
                   type is (autoinc_mapping)
                      call mappings_this_datum%append(trim(this_col%key),this_autoinc_mapping)
                   type is (variable_mapping)
                      call mappings_this_datum%append(trim(this_col%key),this_variable_mapping)
                   type is (function_mapping)
                      call mappings_this_datum%append(trim(this_col%key),this_function_mapping)
                   type is (constant_mapping)
                      call mappings_this_datum%append(trim(this_col%key),this_constant_mapping)
                end select
            enddo

            ! Append the mappings for all columns in this datum level to the output mappings linked list
            write(istr,*) i
            call mappings_ll%append(trim(istr),mappings_this_datum)

            call mappings_this_datum%destroy()
        enddo

    end subroutine extract_mappings

    subroutine extract_column_data(tokens,columns_ll)
        implicit none
        character(len=*), intent(in)             :: tokens(:)    ! Array of string tokens describing the columns
        type(ll),intent(out)                     :: columns_ll   ! List of columns (key = colname, value = coltype)
        integer(kind=jpin)                       :: i,j
        character(len=short_strlen)              :: colname
        character(len=short_strlen)              :: coltype
        integer(kind=jpin)                       :: icoltype

        do i=1,size(tokens)

            ! Extract input of the form:
            ! "seqno@hdr:integer"
            !  <colname>":"<coltype>

            j=index(trim(tokens(i)),":")
            if(j==0)then
                write(0,*) 'Error : Mapping configuration file was not formatted as expected.'
                write(0,*) '        Column : ',trim(tokens(i))
                write(0,*) ' Please use <colname>:<coltype>  formatting.'
                call ifsobs_abort()
            endif
    
            colname = tokens(i)(1:j-1)
            coltype = tokens(i)(j+1:)
    
            ! Fill the column data structure
            select case(trim(coltype))
                case('integer','INTEGER','pk1int','PK1INT')
                   icoltype = ODB_TYPE_INT
                case('real','REAL')
                   icoltype = ODB_TYPE_REAL
                case('double','DOUBLE','pk9real','PK9REAL')
                   icoltype = ODB_TYPE_DOUBLE
                case('string','STRING')
                   icoltype = ODB_TYPE_STR
                case('Bitfield','bitfield','BITFIELD')
                   icoltype = ODB_TYPE_BITFIELD
                case('yyyymmdd','YYYYMMDD')
                   icoltype = ODB_TYPE_YYYYMMDD
                case('hhmmss','HHMMSS')
                   icoltype = ODB_TYPE_HHMMSS
            end select
    
            ! Append to the list of columns
            call columns_ll%append(trim(colname),icoltype)
                
        enddo

    end subroutine extract_column_data

    function parse_autoinc_mapping(mapping_str) result(this_mapping)
        use mappings_mod
        implicit none
        character(len=*),intent(in)          :: mapping_str
        type(autoinc_mapping)                :: this_mapping
    
        this_mapping%inc_by_report = .false.
        this_mapping%inc_by_datum  = .false.
        this_mapping%inc_by_row    = .false.

        select case(mapping_str)
            case("$irep")
                this_mapping%inc_by_report = .true.
            case("$idatum")
                this_mapping%inc_by_datum  = .true.
            case("$irow")
                this_mapping%inc_by_row  = .true.
            case default
                write(0,*) 'SYNTAX ERROR in mapping configuration file.'
                write(0,*) '   Auto-increment variable must be either : $irep, $idatum or $ientry'
                write(0,*) '   Instead found : ',trim(mapping_str)
                call ifsobs_abort()
        end select

    end function parse_autoinc_mapping


    function parse_variable_mapping(in_mapping_str,dims_ll) result(this_mapping)
        use mappings_mod
        implicit none
        character(len=*),intent(in)           :: in_mapping_str
        type(ll), intent(inout)               :: dims_ll
        type(variable_mapping)                :: this_mapping
        character(len=strlen)                 :: mapping_str
        character(len=strlen)                 :: varname
        character(len=strlen)                 :: index_str
        integer(kind=jpin)                    :: i,j
        integer(kind=jpin)                    :: i_dim
        integer(kind=jpin)                    :: dim_id
        integer(kind=jpin)                    :: index_val
        character(len=1), allocatable         :: dim_labels(:)
        integer(kind=jpin), allocatable       :: const_vals(:)

        mapping_str = trim(in_mapping_str)
    
        ! Sanity check the format of the input string
        ! Input string has format "<VARNAME[r,d]>"    
        if(mapping_str(1:1) /= "<")then
            write(0,*) 'ERROR: format of variable mapping string is not as expected.'
            write(0,*) '       Please check your code.'
            call ifsobs_abort()
        endif
    
        mapping_str = trim(mapping_str(2:)) ! Remove leading "<"
    
        varname = ""
        index_str = ""
    
        i = index(mapping_str,"[")

        ! Extract variable name and dimension info
        if(i==0)then  ! Non-indexed variable
            j = index(mapping_str,">")
            varname = trim(mapping_str(1:j-1))
            this_mapping%ndims = 1
            this_mapping%dim_labels(1) = "c"
            this_mapping%const_dim_vals(1) = 1

        else          ! Indexed variable
            varname = trim(mapping_str(1:i-1))
            j = index(mapping_str,">")
            index_str = trim(mapping_str(i:j-1))
            index_val = -1

            call extract_dim_tokens(index_str,dim_labels,const_vals)

            do i_dim = 1,size(dim_labels,dim=1)
               if(.not.dims_ll%has_key(dim_labels(i_dim)))then
                  dim_id = dims_ll%n + 1
                  call dims_ll%append(dim_labels(i_dim),dim_id)
               else
                  call dims_ll%find(dim_labels(i_dim),dim_id)
               endif
               this_mapping%dim_ids(i_dim)        = dim_id
               this_mapping%const_dim_vals(i_dim) = const_vals(i_dim)
               this_mapping%dim_labels(i_dim)     = dim_labels(i_dim)
            enddo

            this_mapping%ndims = size(dim_labels)
            
        endif

        this_mapping%varname = trim(varname)

        if(allocated(dim_labels)) deallocate(dim_labels)
        if(allocated(const_vals)) deallocate(const_vals)
 
    end function parse_variable_mapping

    function parse_constant_mapping(mapping_str,is_string) result(this_mapping)
        use mappings_mod
        implicit none
        character(len=*),intent(in)         :: mapping_str
        logical, intent(in)                 :: is_string
        type(constant_mapping)              :: this_mapping
        real(kind=jprl)                     :: value
        integer(kind=jpin)                  :: iend
    
        ! Detect MDI/NULL
        if((trim(mapping_str) == "NULL").or.(trim(mapping_str) == "null").or. &
         & (trim(mapping_str) == "MDI") .or.(trim(mapping_str) == "mdi"))then
            this_mapping%is_mdi = .true.
            return
        endif
    
        ! Convert from string to real value 
        if(is_string)then
            iend = min(len_trim(mapping_str),jprl)
            value = transfer(mapping_str(1:iend),value)
        else
            read(mapping_str,*) value
        endif
    
        this_mapping%value = value
    
    end function parse_constant_mapping

    subroutine parse_function_mapping(in_mapping_str,required_vars_ll,dims_ll,this_mapping)
        use mappings_mod
        implicit none
        character(len=*),intent(in)         :: in_mapping_str
        type(ll), intent(inout)             :: required_vars_ll
        type(ll), intent(inout)             :: dims_ll
        type(function_mapping),intent(out)  :: this_mapping
        character(len=strlen)               :: mapping_str
        integer(kind=jpin)                  :: i
        character(len=short_strlen)         :: all_args
        type(ll)                            :: args_ll

        mapping_str = in_mapping_str
    
        ! Input string should have the form:   "f(FUNCNAME(ARG))"
        if(mapping_str(1:2) /= "f(")then
            write(0,*) 'ERROR: input to parse_function_mapping did not have expected format.'
            write(0,*) '    Should have the format:  "f(FUNCNAME(ARG))'
            write(0,*) '    But got this : ',trim(in_mapping_str)
            call ifsobs_abort()
        endif
    
        mapping_str = trim(mapping_str(3:))  ! remove leading "f("
    
        ! Extract function name
        i = index(mapping_str,"(")
        this_mapping%function_name = mapping_str(1:i-1)
    
        mapping_str = trim(mapping_str(i+1:))
    
        ! Extract function arguments into linked list of mappings:
        i = index(mapping_str,")")
        all_args = mapping_str(1:i-1)
        call extract_function_arguments(all_args,args_ll,required_vars_ll,dims_ll)
        this_mapping%function_arguments = args_ll

        call args_ll%destroy()
 
    end subroutine parse_function_mapping


    subroutine extract_function_arguments(all_args_str,args_ll,required_vars_ll,dims_ll)
        use mappings_mod
        implicit none
        character(len=*), intent(in)            :: all_args_str
        type(ll), intent(out)                   :: args_ll
        type(ll), intent(inout)                 :: required_vars_ll
        type(ll), intent(inout)                 :: dims_ll
        character(len=strlen)                   :: all_args
        character(len=short_strlen)             :: var_name
        type(variable_mapping)                  :: arg_mapping
        integer(kind=jpin)                      :: i
        !   -make a list of arguments: key = argument string, value = mapping structure
        !   -add any extra variables required from the input data file

        all_args = trim(all_args_str)

        do
             ! Determine if this mapping is a variable mapping or a constant mapping
             if(all_args(1:1) == "<")then  ! Variable mapping
                var_name = ""
                arg_mapping = parse_variable_mapping(trim(all_args),dims_ll)
                var_name = trim(arg_mapping%varname)
                call args_ll%append(trim(var_name),arg_mapping)
                if(.not.required_vars_ll%has_key(trim(var_name))) call required_vars_ll%append(trim(var_name),0)

                ! Advance onto next argument
                i = index(all_args,">") ! Move beyond any indexing info
                all_args = all_args(i+1:)
                i = index(all_args,",") ! Move onto next argument
                all_args = all_args(i+1:)

                ! Exit if all arguments processed
                if(trim(all_args) == "") exit

!            else                        ! TODO: Constant mapping
 
             endif
         enddo

    end subroutine extract_function_arguments

    subroutine extract_dim_tokens(in_str,dim_labels,const_vals)
       ! Extracts dimension tokens from input string of form: "[x,y,4,z]"
       !  Result is an array of dimension token strings ["x","y","c",z"]
       !   and an array of constant values              [-1 ,-1 , 4 ,-1]
  
       implicit none
  
       character(len=*), intent(in)                  :: in_str
       character(len=1), allocatable, intent(out)    :: dim_labels(:)
       integer(kind=jpin), allocatable, intent(out)  :: const_vals(:)
       integer(kind=jpin)                            :: ndims
       character(len=strlen)                         :: sub_str
       character(len=16)                             :: dim_token
       integer(kind=jpin)                            :: i
       integer(kind=jpin)                            :: idims
  
       ! Count number of dimensions
       ndims = 0
       i = index(in_str,"[") ! Move beyond any indexing info
       if(i==0)then
          write(0,*) "ERROR : mapping_parser_mod % extract_dim_tokens()"
          write(0,*) "        Problem while parsing dataset dimensions."
          write(0,*) "        Unexpected input string."
          write(0,*) "        Expected input of the form '[x,y,r,d]'"
          write(0,*) "        But received this input : ",trim(in_str)
          call ifsobs_abort()
       endif
  
       sub_str = in_str(i+1:)
       ndims = 1
       do while (index(sub_str,",") /= 0)
         ndims = ndims + 1
         sub_str = sub_str(index(sub_str,",")+1:)
       enddo
  
       ! Allocate output arrays to required number of dimensions
       allocate(dim_labels(ndims))
       allocate(const_vals(ndims))
       dim_labels(:)   = ""
       const_vals(:) = -1
  
       ! Extract and save the individual tokens
       i = index(in_str,"[") ! Move beyond any indexing info
       sub_str = in_str(i+1:)
       do idims=1,ndims
         i = index(sub_str,",")
         if(i /= 0)then
             dim_token = adjustl(sub_str(:i-1))
         else
             dim_token = adjustl(sub_str(:index(sub_str,"]")-1))
         endif
  
         ! Identify constant index (numeric rather than character)
         if(any(["1","2","3","4","5","6","7","8","9","0"] == dim_token(1:1)))then
            dim_labels(idims) = "c"
            read(dim_token,'(i8)') const_vals(idims)
         else
            dim_labels(idims) = dim_token(1:1)
         endif
  
         sub_str = sub_str(index(sub_str,",")+1:)
       enddo
  
    end subroutine extract_dim_tokens


end module mapping_parser_mod
