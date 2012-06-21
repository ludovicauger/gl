#define MAXLEN 256
      PROGRAM mrfscopy

#ifdef NAG
      use f90_unix_env, only: getarg, iargc
#endif

      USE MPL_MODULE

      implicit none

      integer iret, argc
      integer vnproc, nproc, myproc

#ifndef NAG
      integer  iargc
      external iargc, getarg
#endif
      integer  x_iargc
      external x_iargc, x_getarg

      integer, parameter :: megabyte = 1048576

      integer :: readsize  =  4 * megabyte
      integer :: writesize =  4 * megabyte
      integer :: prealloc  =  8 * megabyte
      integer :: extent    =  0
      integer :: lockstep  =  0
      integer :: verbose   =  0

      character(len= MAXLEN ) ::  &
     &     program     = ' ', &
     &     input_file  = ' ', &
     &     output_file = ' ', &
     &     dir_file    = ' '

      character(len=4096) cline

      logical :: has_dir_file = .FALSE.

      INTERFACE
         SUBROUTINE parse_args( &
     &        func_iargc, func_getarg, &
     &        argc, &
     &        program, &
     &        input_file, &
     &        output_file, &
     &        dir_file, &
     &        readsize, writesize, prealloc, extent, vnproc, &
     &        lockstep, &
     &        verbose)
         implicit none
         integer  func_iargc
         external func_iargc, func_getarg
         integer, intent(out) :: argc
         integer, intent(inout), TARGET :: readsize
         integer, intent(inout), TARGET :: writesize
         integer, intent(inout), TARGET :: prealloc
         integer, intent(inout), TARGET :: extent
         integer, intent(inout), TARGET :: vnproc
         integer, intent(inout)         :: lockstep
         integer, intent(inout)         :: verbose
         
         character(len=*), intent(inout) :: program
         character(len=*), intent(inout), TARGET ::  &
     &        input_file, output_file, dir_file
         END SUBROUTINE parse_args
      END INTERFACE



      CALL mpl_init(LDINFO=.FALSE.)
      nproc  = MPL_NUMPROC
      myproc = MPL_RANK
      vnproc = nproc

      if (myproc == 1) then
         CALL parse_args( &
     &        iargc, getarg, &
     &        argc, &
     &        program, &
     &        input_file, &
     &        output_file, &
     &        dir_file, &
     &        readsize, writesize, prealloc, extent, vnproc, &
     &        lockstep, &
     &        verbose)
      else
         call getarg(0,program)
      endif

      has_dir_file = (myproc == 1 .and. dir_file /= ' ')

      if (has_dir_file)  &
     &     open(10, file=trim(dir_file), status='old', &
     &     err=9999)

      LOOP: do
         if (has_dir_file) then
!--   Initialize
            readsize  =  4 * megabyte
            writesize =  4 * megabyte
            prealloc  =  8 * megabyte
            extent    =  0
            lockstep  =  0
            verbose   =  0
            vnproc    = nproc
            input_file  = ' '
            output_file = ' '
            dir_file = ' '

            cline = ' '
            read(10, '(a)', end=99, err=98) cline
            CALL x_set_args(program, cline)
            CALL parse_args( &
     &           x_iargc, x_getarg, &
     &           argc, &
     &           program, &
     &           input_file, &
     &           output_file, &
     &           dir_file, &
     &           readsize, writesize, prealloc, extent, vnproc, &
     &           lockstep, &
     &           verbose)
            goto 100

 98         continue
            write(0,*)'*** Error while reading directive file'
            CALL mpl_abort('Check validity of the directive file "' &
     &           //trim(adjustl(dir_file))//'"')

 99         continue
            argc = -1
            close(10)
         endif

 100     continue
         call pseudo_main(argc, &
     &        trim(program)//char(0),  &
     &        trim(input_file)//char(0),  &
     &        trim(output_file)//char(0), &
     &        readsize, writesize, prealloc, extent, vnproc, &
     &        lockstep, &
     &        verbose)

         if (argc == -1) exit LOOP

         argc = -1
      enddo LOOP

      CALL mpl_end(iret)
      stop

 9999 continue
      write(0,*)'*** Unable to open directive file "'// &
     &     trim(dir_file)//'"'
      CALL mpl_abort('*** ERROR ***')

      END PROGRAM mrfscopy




      SUBROUTINE parse_args( &
     &     func_iargc, func_getarg, &
     &     argc, &
     &     program, &
     &     input_file, &
     &     output_file, &
     &     dir_file, &
     &     readsize, writesize, prealloc, extent, vnproc, &
     &     lockstep, &
     &     verbose)

      USE MPL_MODULE
      integer func_iargc
      external func_iargc, func_getarg

      integer, intent(out) :: argc

      integer, intent(inout), TARGET :: readsize
      integer, intent(inout), TARGET :: writesize
      integer, intent(inout), TARGET :: prealloc
      integer, intent(inout), TARGET :: extent
      integer, intent(inout), TARGET :: vnproc
      integer, intent(inout)         :: lockstep
      integer, intent(inout)         :: verbose

      character(len=*), intent(inout) :: program
      character(len=*), intent(inout), TARGET ::  &
     &     input_file, output_file, dir_file

      integer j, k
      character(len= MAXLEN ) :: arg

      logical on_error
      integer, pointer :: next
      character(len= MAXLEN ), pointer :: cnext

      nullify(next)
      nullify(cnext)

      call func_getarg(0,program)

      argc = func_iargc()

      k = 1
      on_error = .FALSE.

      do j=1,argc
         call func_getarg(j, arg)

         if (associated(next)) then
            call kmg(trim(arg)//char(0), arg)
            read(arg,'(i12)') next
            nullify(next)
         else if (associated(cnext)) then
            cnext = arg
            nullify(cnext)
         else if (arg == '-i') then
            cnext => input_file
         else if (arg == '-o') then
            cnext => output_file
         else if (arg == '-D') then
            cnext => dir_file
         else if (arg == '-r') then
            next => readsize
         else if (arg == '-w') then
            next => writesize
         else if (arg == '-p') then
            next => prealloc
         else if (arg == '-e') then
            next => extent
         else if (arg == '-n') then
            next => vnproc
         else if (arg == '-L') then
            lockstep = 1
         else if (arg == '-v') then
            verbose = 1
         else
            on_error = .TRUE.
         endif
      enddo

      if (on_error) then
         CALL mpl_abort('PARSE_ARGS: Invalid arguments')
      endif

      if (input_file  /= ' ') k = k + 1
      if (output_file /= ' ') k = k + 1

      argc = k

      if (verbose == 1) then
         write(0,*)'argc=',argc
         write(0,*)'program="',trim(program),'"'
         write(0,*)'input_file="',trim(input_file),'"'
         write(0,*)'output_file="',trim(output_file),'"'
         write(0,*)'dir_file="',trim(dir_file),'"'
      endif

      END SUBROUTINE parse_args



      SUBROUTINE x_set_args(program, cline)
      implicit none
      character(len=*), intent(in) ::  &
     &     program, &
     &     cline

      external x_blkdata

      integer j, k, line_len
      logical in_space

      character(len= MAXLEN )  program_name
      character(len=4096) input_line
      common /x_info_1/ program_name, input_line

      integer numargs
      common /x_info_2/ numargs

      integer, pointer :: idx_argv(:), len_argv(:)
      common /x_info_3/ idx_argv, len_argv

      program_name = trim(adjustl(program))
      input_line   = trim(adjustl(cline))

      line_len = len_trim(input_line)

      in_space = .TRUE.
      numargs = 0
      j = 0
      do while (j < line_len)
         j = j + 1
         if (in_space .and. input_line(j:j) /= ' ') then
            numargs = numargs + 1
            in_space = .FALSE.
         else if (input_line(j:j) == ' ') then
            in_space = .TRUE.
         endif
      enddo

!      write(0,*)'cline     ="'//trim(cline)//'"'
!      write(0,*)'input_line="'//trim(input_line)//'"'
!      write(0,*)'           "123456789-123456789-123456789-123456789-"'
!      write(0,*)'line_len=',line_len
!      write(0,*)'numargs =',numargs

      if (associated(idx_argv)) then
         deallocate(idx_argv)
         nullify(idx_argv)
      endif

      if (associated(len_argv)) then
         deallocate(len_argv)
         nullify(len_argv)
      endif

      allocate(idx_argv(numargs))
      allocate(len_argv(numargs))

      in_space = .TRUE.
      k = 0
      j = 0
      do while (j < line_len)
         j = j + 1
         if (in_space .and. input_line(j:j) /= ' ') then
            k = k + 1
            idx_argv(k) = j
            len_argv(k) = 0
            in_space = .FALSE.
         else if (input_line(j:j) == ' ') then
            in_space = .TRUE.
         endif

         if (input_line(j:j) /= ' ') len_argv(k) = len_argv(k) + 1
      enddo

!      write(0,*)'idx_argv=',idx_argv
!      write(0,*)'len_argv=',len_argv

      END SUBROUTINE x_set_args


      FUNCTION x_iargc()
      implicit none
      integer x_iargc
      integer numargs
      common /x_info_2/ numargs
      x_iargc = numargs
      END FUNCTION x_iargc


      SUBROUTINE x_getarg(i, arg)
      implicit none
      integer, intent(in)           :: i
      character(len=*), intent(out) :: arg

      character(len= MAXLEN )  program_name
      character(len=4096) input_line
      common /x_info_1/ program_name, input_line

      integer numargs
      common /x_info_2/ numargs

      integer, pointer :: idx_argv(:), len_argv(:)
      common /x_info_3/ idx_argv, len_argv

      arg = ' '
      if (numargs >= 0) then
         if (i == 0) then
            arg = trim(adjustl(program_name))
         else if (i >= 1 .and. i <= numargs) then
            arg = input_line(idx_argv(i):idx_argv(i)+len_argv(i)-1)
         endif
      endif

      END SUBROUTINE x_getarg


      BLOCK DATA x_blkdata
      implicit none
      integer numargs
      common /x_info_2/ numargs
      data numargs/-1/
      END BLOCK DATA x_blkdata

