program TestBufrWrapper

  use bufrwrapper
  use ErrorHandler, only: no_error, program_abort

  implicit none
  Type(BufrFileType)    :: BufrFile
  Type(BufrMessageType) :: BufrMsg
  integer               :: error_flag
  integer               :: NrMsgs

  !-------------------------------------------------------
  print *,"---"
  print *,"Test BufrFile type handling"
  call InitBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"InitBufrFile")  
  call SetBufrFileName(BufrFile,"DummyFileName.BUFR",error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"SetBufrFileName")
  call SetBufrFileMode(BufrFile,mode_read,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"SetBufrFileMode")

  call PrintBufrFileProperties(BufrFile,"TestBufrFile")

  print *,"GetBufrFileName(BufrFile) = ",trim(GetBufrFileName(BufrFile))
  print *,"GetBufrFileMode(BufrFile) = ",GetBufrFileMode(BufrFile)

  ! try this function on a not existing dummy filename to test its robustness
  NrMsgs = GetNrBufrMsgs(BufrFile)
  print *,"Dummy file has: ",NrMsgs," BUFR msgs"

  !-------------------------------------------------------
  print *,"---"
  print *,"start reading test"
  call InitBufrFile(BufrFile,error_flag,"Testfile.BUFR",mode_read)
  if (error_flag .ne. no_error) call program_abort(error_flag,"InitBufrFile")

  NrMsgs = GetNrBufrMsgs(BufrFile)
  print *,"file has: ",NrMsgs," BUFR msgs"

  call OpenBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"OpenBufrFile")
  print *,"reading 1st msg:"
  call ReadNextBufrMsg(BufrFile,BufrMsg,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"ReadNextBufrMsg")
  print *,"reading test done"
  call CloseBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"CloseBufrFile")

  !-------------------------------------------------------
  print *,"---"
  print *,"start writing test"
  call InitBufrFile(BufrFile,error_flag,"Testfile2.BUFR",mode_write)
  if (error_flag .ne. no_error) call program_abort(error_flag,"InitBufrFile")
  call OpenBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"OpenBufrFile")
  print *,"writing 1st msg:"
  call WriteBufrMsg(BufrFile,BufrMsg,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"WriteBufrMsg")
  print *,"writing 2nd msg:"
  call WriteBufrMsg(BufrFile,BufrMsg,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"WriteBufrMsg")
  print *,"writing test done"
  call CloseBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"CloseBufrFile")

  call SetBufrFileMode(BufrFile,mode_read,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"SetBufrFileMode")
  NrMsgs = GetNrBufrMsgs(BufrFile)
  print *,"file has: ",NrMsgs," BUFR msgs"
  !-------------------------------------------------------
  print *,"---"

end program TestBufrWrapper
