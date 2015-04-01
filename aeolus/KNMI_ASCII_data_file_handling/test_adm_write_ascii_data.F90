program  test_adm_write_ascii_data
  !---------------------------------------------
  !  #[ Description
  !---------------------------------------------------
  ! a little test program to test the
  ! adm_write_ascii_data module
  !---------------------------------------------------
  !    Written by:  J. de Kloe, KNMI.
  !    created:     06-10-2004
  !
  ! Modifications:
  ! 06-Nov-2005 J. de Kloe   small fileformat change
  ! 10-Sep-2013 J. de Kloe   contributed to the L2BP software package
  ! 10-Sep-2013 J. de Kloe   updated to use 8 byte reals and added ParKind1
  !
  !---------------------------------------------------
  !  #]
  !  #[ Used modules
  USE adm_write_ascii_data, only: open_ascii_file, close_ascii_file
  USE adm_write_ascii_data, only: init_adm_write_module
  USE adm_write_ascii_data, only: asciidata_file_descriptor
  USE adm_write_ascii_data, only: output_list_type, init_output_list
  USE adm_write_ascii_data, only: destroy_output_list
  USE adm_write_ascii_data, only: add_item_to_list, fill_list_item
  USE adm_write_ascii_data, only: print_list_item, print_all_list_items
  USE adm_write_ascii_data, only: write_all_list_items, write_list_header
  USE adm_write_ascii_data, only: read_all_list_items, sep_space !, sep_comma

  ! support modules
  USE ParKind1, only: ! For compatability with ECMWF-IFS build.
  USE numerics, only: r8_
  USE ErrorHandler, only: no_error
  USE Logging, only: program_abort
  !  #]
  !  #[ Variables and parameters
  IMPLICIT NONE
  character(len=256)              :: filename
  TYPE(asciidata_file_descriptor) :: fd
  TYPE(output_list_type)          :: list

  integer :: i, error_flag

  integer :: height_start
  integer :: height_end
  real(r8_) :: pressure
  real(r8_) :: temperature
  real(r8_) :: wind_u
  real(r8_) :: wind_v
  real(r8_) :: wind_w
  real(r8_) :: prec_speed_w_p
  real(r8_) :: beta_a
  real(r8_) :: sigma_a
  real(r8_) :: beta_c
  real(r8_) :: sigma_c
  real(r8_) :: beta_m
  !  #]
  !---------------------------------------------
  !  #[ program test code for writing ascii

  error_flag = no_error

  call init_adm_write_module(set_verbose=.true.,set_separator=sep_space)
!  call init_adm_write_module(set_verbose=.true.,set_separator=sep_comma)

  ! list definition:
  call init_output_list(list,50)

  call add_item_to_list(list,1,"start height",    "hs", "1 m",  "i6", error_flag, missing_int=-999)
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")
  call add_item_to_list(list,2,"end height",      "he", "1 m",  "i6", error_flag, missing_int=-999)
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")
  call add_item_to_list(list,3,"pressure",        "p",  "1 hPa","f6.1",error_flag, missing_real=-999._r8_)
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")
  call add_item_to_list(list,4,"temperature",     "T",  "1 K",  "f5.1",error_flag, missing_real=-99._r8_)
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")
  call add_item_to_list(list,5,"west-to-east wind component",  "u","1 m/s","f5.1",error_flag, missing_real=999._r8_)
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")
  call add_item_to_list(list,6,"south-to-north wind component","v","1 m/s","f5.1",error_flag, missing_real=999._r8_)
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")
  call add_item_to_list(list,7,"upward wind component",        "w","1 m/s","f5.1",error_flag, missing_real=999._r8_)
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")
  call add_item_to_list(list,8,"upward precipitation speed", "w_p","1 m/s","f5.1",error_flag, missing_real=999._r8_)
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")

  ! below this point check format again 

  call add_item_to_list(list, 9,"aerosol backscatter",   "beta_a","1/(m.sr)","f5.1",error_flag, missing_real=-1._r8_)
  ! remark: beta_a could include snow and sand close to the surface
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")
  call add_item_to_list(list,10,"aerosol extinction",    "sigma_a","1/m",    "f5.1",error_flag, missing_real=-1._r8_)
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")
  call add_item_to_list(list,11,"cloud backscatter",     "beta_c","1/(m.sr)","f5.1",error_flag, missing_real=-1._r8_)
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")
  call add_item_to_list(list,12,"cloud extinction",      "sigma_c","1/m",    "f5.1",error_flag, missing_real=-1._r8_)
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")
  call add_item_to_list(list,13,"molecular backscatter", "beta_m","1/(m.sr)","es10.3e2",error_flag, missing_real=-1._r8_)
  if (error_flag .ne. no_error) call program_abort(error_flag, "add_item_to_list")
  ! remark: molecular extinction (unit [1/m]) is obtained by:
  !           sigma_m = beta_m * 8*pi/3

  ! example data values are:

  !height_start = missing_indicator_integer
  height_start =   0 ! start position for this bin in the profile
  call fill_list_item(list,1,height_start, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")
  height_end   = 125 ! end position for this bin in the profile
  call fill_list_item(list,2,height_end, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")

  !pressure = missing_indicator_real;  call fill_list_item(list, 3,pressure)
  pressure = 1009.1_r8_
  call fill_list_item(list, 3,pressure, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")
  temperature = 274.5_r8_
  call fill_list_item(list, 4,temperature, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")
  wind_u = 75.5_r8_
  call fill_list_item(list, 5,wind_u, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")
  wind_v = -49.6_r8_
  call fill_list_item(list, 6,wind_v, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")
  wind_w = 23.3_r8_
  call fill_list_item(list, 7,wind_w, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")
  prec_speed_w_p = 2.0_r8_
  call fill_list_item(list, 8,prec_speed_w_p, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")
  beta_a = 1.0_r8_
  call fill_list_item(list, 9,beta_a, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")
  sigma_a = 2.0_r8_
  call fill_list_item(list,10,sigma_a, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")
  beta_c = 3.0_r8_
  call fill_list_item(list,11,beta_c, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")
  sigma_c = 4.0_r8_
  call fill_list_item(list,12,sigma_c, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")
  beta_m = 5.0_r8_
  call fill_list_item(list,13,beta_m, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "fill_list_item")

  print *,"REALACC(12)"
  call print_all_list_items(list, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag, "print_all_list_items")
  print *,"ENDREALACC"

  filename = "test_ascii_file.dat"
  call open_ascii_file(fd, filename, error_flag, writemode=.true., overwrite=.true.)
  if (error_flag .ne. no_error) call program_abort(error_flag, "open_ascii_file")

  call write_list_header(fd, list, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "write_list_header")
  DO i=1,20
     call write_all_list_items(fd, list, error_flag)  
     if (error_flag .ne. no_error) call program_abort(error_flag, "write_all_list_items")
  END DO

  call close_ascii_file(fd, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "close_ascii_file")

  !  #]  
  !---------------------------------------------
  !  #[ program test code for reading ascii
  filename = "test_ascii_file.dat"
  call open_ascii_file(fd, filename, error_flag, readmode=.true.)
  if (error_flag .ne. no_error) call program_abort(error_flag, "open_ascii_file")

  print *,"REALACC(12)"
  ! the list has been defined above in the writing test
  call read_all_list_items(fd, list, error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag, "read_all_list_items")

  DO i=1,15
     print *,i," int_data = ",list%item(i)%int_data,&
               " real_data = ",list%item(i)%real_data
  END DO
  print *,"ENDREALACC"
  
  call destroy_output_list(list)
  !  #]
  !---------------------------------------------
end program test_adm_write_ascii_data
