      SUBROUTINE include_file(log_io,io,filename)
      implicit none
      integer, intent(in)       :: log_io,io
      character*(*), intent(in) :: filename
! === END OF INTERFACE BLOCK ===
      integer unitno
      logical file_exist
      character*80 textline

      inquire(file=filename,exist=file_exist)

      if (file_exist) then

         unitno = io + 1
         write(log_io,*)"Including file "//trim(adjustl(filename))
         open(unitno,file=filename,status='old')
         do
            read(unitno,'(a)',end=99) textline
            write(io,'(a)') trim(textline)
         enddo
 99      continue
         close(unitno)

      else

         write(log_io,*)
     $        '*** Include file "'//trim(adjustl(filename))//
     $        '" does not exist'
         write(io,'(a)')
     $        '% Include file "'//trim(adjustl(filename))//
     $        '" does not exist'
      endif

      END SUBROUTINE include_file
      




