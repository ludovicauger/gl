program TestStringTools

  ! Modifications:
  !     12-May-2006  D. Tan       Null use of ParKind1 module
  !   07-Sep-2006  J. de Kloe   added tests for Split_path_and_filename()
  !   08-Sep-2006  J. de Kloe   added tests for Join_path_and_filename()
  !   13-Dec-2006  J. de Kloe   added some trim() statements

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE StringTools

  implicit none
  character(len=50)               :: txt
  character(len=1), dimension(50) :: chararr
  character(len=1)                :: tempchar
  character(len=50)               :: path_and_filename
  character(len=256)              :: path, filename
  integer :: i, strlen

  ! init and print 
  txt(:)     = ' '
  chararr(:) = ' '
  print *,"txt                   = [",txt,"]"
  print *,"string2chararray(txt) = [",chararr,"]"

  ! fill with a test value and print
  txt = "Hello world"
  print *,"trim(txt)             = [",trim(txt),"]"

  ! test the case functions and print
  print *,"to_lowercase(txt)     = [",to_lowercase(txt),"]"
  print *,"to_uppercase(txt)     = [",to_uppercase(txt),"]"

  ! convert to chararr and print
  chararr = string2chararray(txt)
  print *,"string2chararray(txt) = [",chararr,"]"

  ! reverse the chararr as test
  strlen=len_trim(txt)
  DO i=1,strlen/2
     tempchar            = chararr(i)
     chararr(i)          = chararr(strlen+1-i)
     chararr(strlen+1-i) = tempchar
  END DO

  ! convert back to a string and print
  txt = chararray2string(chararr)
  print *,"trim(txt)             = [",trim(txt),"]"

  txt = "This is a test"
  print *,"test string: [",trim(txt),"]"
  print *,"contains_spaces(txt) = ",contains_spaces(txt)
  txt = "Thisisatestwithoutspaces"
  print *,"test string: [",trim(txt),"]"
  print *,"contains_spaces(txt) = ",contains_spaces(txt)

  print *,"Testing splitting of path-file strings"

  path_and_filename = "a_normal_dummy_dir/with_a_file.txt"
  print *,"path_and_filename = ["//trim(path_and_filename)//"]"
  call Split_path_and_filename(path_and_filename,path,filename)
  print *,"path     = ["//trim(path)//"]"
  print *,"filename = ["//trim(filename)//"]"

  path_and_filename = "a_dir_without_file/"
  print *,"path_and_filename = ["//trim(path_and_filename)//"]"
  call Split_path_and_filename(path_and_filename,path,filename)
  print *,"path     = ["//trim(path)//"]"
  print *,"filename = ["//trim(filename)//"]"

  path_and_filename = "a_file_without_dir.txt"
  print *,"path_and_filename = ["//trim(path_and_filename)//"]"
  call Split_path_and_filename(path_and_filename,path,filename)
  print *,"path     = ["//trim(path)//"]"
  print *,"filename = ["//trim(filename)//"]"

  print *,"Testing joining of path-file strings"

  path     = ""
  filename = "dummyfilename"
  print *,"path     = ["//trim(path)//"]"
  print *,"filename = ["//trim(filename)//"]"
  print *,"path_and_filename = ",trim(Join_path_and_filename(path,filename))

  path     = "Test"
  filename = "dummyfilename"
  print *,"path     = ["//trim(path)//"]"
  print *,"filename = ["//trim(filename)//"]"
  print *,"path_and_filename = ",trim(Join_path_and_filename(path,filename))

  path     = "Test/"
  filename = "dummyfilename"
  print *,"path     = ["//trim(path)//"]"
  print *,"filename = ["//trim(filename)//"]"
  print *,"path_and_filename = ",trim(Join_path_and_filename(path,filename))

  path     = "Test/"
  filename = ""
  print *,"path     = ["//trim(path)//"]"
  print *,"filename = ["//trim(filename)//"]"
  print *,"path_and_filename = ",trim(Join_path_and_filename(path,filename))

end program TestStringTools
