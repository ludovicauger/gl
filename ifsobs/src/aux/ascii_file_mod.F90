module ascii_file_mod
    use dbase_kinds_mod
    use ifsobs_abort_mod
    implicit none

    type ascii_file
        character(len=strlen)           :: filename
        integer(kind=jpin)              :: handle
       
    contains
        procedure                       :: open
        procedure                       :: readline
        procedure                       :: count_lines
        procedure                       :: rewind
        procedure                       :: close
    end type ascii_file

contains

    function open(this,filename,status) result(rc)
        implicit none
        class(ascii_file), intent(inout)        :: this
        character(len=*), intent(in)            :: filename
        character(len=*), intent(in), optional  :: status
        character(len=short_strlen)             :: file_status
        integer(kind=jpin)                      :: rc
        
        file_status = "unknown"
        if(present(status)) file_status=trim(status)
 
        this%filename = trim(filename)

        open(newunit=this%handle,file=trim(filename),iostat=rc,status=file_status)

        if(rc /= 0)then
            write(0,*) 'ERROR : ascii_file_mod % open'
            write(0,*) '        There was a problem opening file : ',trim(filename)
            write(0,*) '        Return code = ',rc
            call ifsobs_abort()
        endif

    end function open

    function readline(this,comment,ignore_leading,rc,eof) result(line_str)
        implicit none
        class(ascii_file), intent(in)                   :: this
        character(len=*), intent(in), optional          :: comment
        logical, intent(in), optional                   :: ignore_leading
        integer(kind=jpin), intent(inout), optional     :: rc
        logical,optional                                :: eof
        character(len=long_strlen)                      :: line_str
        integer(kind=jpin)                              :: i,irc

        line_str = ""
        read(this%handle,'(a)',iostat=irc) line_str

        ! Comments: strip off everything after comment character
        if(present(comment))then
            i = index(trim(line_str),comment)
            if(i /= 0) line_str = line_str(1:i-1)
        endif

        ! Ignore leading spaces if requested
        if(present(ignore_leading)) line_str = adjustl(line_str) 

        if(present(eof))then
            eof = .false.
            if(irc < 0) eof = .true.
        endif
        
        if(present(rc)) rc = irc

    end function readline

    function count_lines(this,comment,ignore_leading,only_content) result(n_lines)
        implicit none

        class(ascii_file), intent(inout)        :: this
        character(len=*), intent(in), optional  :: comment
        logical, intent(in), optional           :: ignore_leading
        logical, intent(in), optional           :: only_content
        character(len=long_strlen)              :: line_str
        integer(kind=jpin)                      :: n_lines
        logical                                 :: eof
        logical                                 :: llonly_content

        ! Decide whether to only count content lines (those that are not empty)
        if(present(only_content))then
            llonly_content = only_content
        else
            llonly_content = .false.
        endif

        eof = .false.
        n_lines = 0
        do while(.not.eof)
            line_str = this%readline(comment,ignore_leading,eof=eof)
            if(llonly_content)then
                if(trim(line_str) == "") cycle
            endif
            if(.not.eof)then
                 n_lines = n_lines + 1
            endif
        enddo

        rewind(this%handle)

    end function count_lines

    subroutine rewind(this)
        implicit none
        class(ascii_file), intent(inout)                :: this

        rewind(this%handle)

    end subroutine rewind

    function close(this) result(rc)
        implicit none
        class(ascii_file), intent(inout)                :: this
        integer(kind=jpin)                              :: rc

        close(this%handle,iostat=rc)

        if(rc /= 0)then
            write(0,*) 'ERROR closing file : ',trim(this%filename)
            write(0,*) '  Return code = ',rc
            call ifsobs_abort()
        endif

    end function close

end module ascii_file_mod
