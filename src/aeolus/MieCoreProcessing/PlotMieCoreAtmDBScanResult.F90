program PlotMieCoreAtmDBScanResult
  !  #[ Description
  !---------------------------------------------------
  ! purpose: inspect the results produced by the 
  !          MieCoreScan program and make statistics
  !          
  !    Written by:  Jos de Kloe.
  !    created:     08-Jan-2009
  !
  !---------------------------------------------------
  !  #]
  !  #[ Modifications:
  !  08-Jan-2008 J. de Kloe initial version
  !  09-Jan-2008 J. de Kloe added SNR
  !  09-Jan-2008 J. de Kloe added rejection logic
  !  02-Feb-2009 J. de Kloe replaced prof_nr by obs_nr
  !
  !  #]
  !  #[ modules used
  USE gnuplot_module, only: gp_plot_type, gp_init_plot, &
                            gp_set_plot_property, gp_add_dataset, &
                            gp_add_3d_dataset, &
                            gp_create_plot, gp_close_plot, &
                            DataStyle_Lines, DataStyle_LinesPoints, &
                            DataStyle_Points, &
                            gp_color_blue, &
                            gp_line_full, &
                            output_type_ps, output_type_eps, output_type_png,&
                            gp_palette_white_blue
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE Numerics, only: r8_, missing_indicator_real, missing_real
  USE ErrorHandler, only: no_error, error_cmdline_options, program_abort
  USE LunManager, only: get_lun, free_lun
  USE Binning, only: binned_2D_data_type, init_2D_bin, add_to_2D_bin, &
                     close_2D_bin, print_2D_bin
  !  #]
  !  #[ parameter settings
  implicit none

  character(len=*), parameter :: plot_filename  = "Testplot" ! without ext
  !integer,          parameter :: output_type    = output_type_ps
  integer,          parameter :: output_type    = output_type_png

  ! binning settings (used when producing contour plots)
  integer, parameter :: NrSteps_x = 101
  integer, parameter :: NrSteps_y = 101

  !  #]
  !  #[ parameters, variables and types

  integer   :: nr_of_arguments, current_arg_nr
  character(len=256) :: arg

  integer :: fileunit, n
  integer :: line_count, error_flag
  integer :: count_accepted, count_rejected, count_displayed
  logical :: do_contour_plot
  logical :: ForceZeroSymm

  integer, parameter :: maxlen_dataline = 512
  character(len=maxlen_dataline) :: dummyline, line
  character(len=maxlen_dataline) :: commentline

  character(len=256) :: InputFileName  
  character(len=50)  :: txt_val
  real(r8_)          :: Min_Val,   Max_Val
  real(r8_)          :: Min_Val_x, Max_Val_x
  real(r8_)          :: Min_Val_y, Max_Val_y
  real(r8_)          :: xstep, ystep
  integer            :: i
  type(binned_2D_data_type) :: bin
  real(r8_), dimension(NrSteps_x) :: xbin_array 
  real(r8_), dimension(NrSteps_y) :: ybin_array 

  integer, parameter :: maxlen_varname = 50
  character(len=maxlen_varname) :: varname
  character(len=maxlen_varname) :: name_var1
  character(len=maxlen_varname) :: name_var2

  real(r8_), dimension(:), pointer :: x,y
  real(r8_) :: var1, var2

  logical :: passed, display_info

  type collected_data_type
     real(r8_) :: obs_nr  ! observation number
     real(r8_) :: bin_nr  ! rangebin number
     real(r8_) :: alt_bottom           ! bottom alt. for this rangebin
     real(r8_) :: alt_top              ! top alt. for this rangebin
     real(r8_) :: LOS_windspeed_top    ! derived from simulation input
     real(r8_) :: LOS_windspeed_bottom ! derived from simulation input
     real(r8_) :: LOS_windspeed_min    ! derived from simulation input
     real(r8_) :: LOS_windspeed_max    ! derived from simulation input
     real(r8_) :: LOS_windspeed_avg    ! derived from simulation input
     real(r8_) :: LOS_Wind_shear       ! derived from simulation input
     real(r8_) :: beta_a_top           ! derived from simulation input
     real(r8_) :: beta_a_bottom        ! derived from simulation input
     real(r8_) :: beta_a_min           ! derived from simulation input
     real(r8_) :: beta_a_max           ! derived from simulation input
     real(r8_) :: beta_a_avg           ! derived from simulation input
     real(r8_) :: beta_a_shear         ! derived from simulation input
     real(r8_) :: PeakLoc              ! Mie Core output
     real(r8_) :: FWHM                 ! Mie Core output
     real(r8_) :: Offset               ! Mie Core output
     real(r8_) :: OffsetSub            ! Mie Core output
     real(r8_) :: PeakHeight           ! Mie Core output
     real(r8_) :: ResErr               ! Mie Core output
     real(r8_) :: ValFlag              ! Mie Core output
     real(r8_) :: NumIt                ! Mie Core output
     real(r8_) :: FoundWindSpeed       ! derived from Mie Core Output
     real(r8_) :: Windspeed_Error      ! derived from Mie Core Output
     real(r8_) :: SNR                  ! derived from ACCD counts
     character(len=maxlen_dataline) :: line
  end type collected_data_type

  type(collected_data_type) :: all_data

  type restriction_list_type
     integer :: nr_of_restrictions
     type(restriction_type), pointer :: first_restriction
     type(restriction_type), pointer :: last_restriction
  end type restriction_list_type

  type restriction_type
     character(len=maxlen_varname) :: varname
     real(r8_) :: min_allowed_value
     real(r8_) :: max_allowed_value
     integer   :: action
     type(restriction_type), pointer :: next_restriction
  end type restriction_type

  ! possible actions for the restriction type
  integer, parameter :: action_undefined    = -1
  integer, parameter :: action_dont_use     =  1
  integer, parameter :: action_display_info =  2

  type(restriction_list_type), pointer :: restriction_list

  type dynamic_array
     integer :: nr_of_items
     type(dynamic_array_item), pointer :: first_item
     type(dynamic_array_item), pointer :: last_item
     character(len=maxlen_varname) :: name_var1
     character(len=maxlen_varname) :: name_var2
  end type dynamic_array

  type dynamic_array_item
     integer   :: counter
     real(r8_) :: var1
     real(r8_) :: var2
     type(dynamic_array_item), pointer :: next_item
  end type dynamic_array_item

  ! use a dynamic array for storing the data, since we don't know
  ! in advance how much data the input file will hold,
  ! and I don't want to scan the file twice (this time)

  type(dynamic_array), pointer :: dyn_arr
  
  ! define a plotting structure to allow plotting the data
  type(gp_plot_type) :: gp

  !  #]
  !  #[ init
  nullify(dyn_arr)
  allocate(dyn_arr)
  call DynamicArray_Init(dyn_arr)

  nullify(restriction_list)
  allocate(restriction_list)
  call Restriction_List_Init(restriction_list)

  nullify(x,y)

  count_accepted  = 0
  count_rejected  = 0
  count_displayed = 0

  ! default values
  InputFileName="[undefined]"
  name_var1="Windspeed_Error"
  name_var2="ResErr"
  commentline="[undefined]"
  do_contour_plot = .false.
  ForceZeroSymm   = .false.

  !  #]
  !  #[ commandline handling
  nr_of_arguments = iargc_aeolus()

  IF (nr_of_arguments .lt. 1) THEN
     print *,"ERROR: commandline argument(s) are missing"
     call PrintUsage
     call program_abort(error_cmdline_options,"PlotMieCoreAtmDBScanResult")
  END IF

  current_arg_nr = 0
  argloop: do while (current_arg_nr .lt. nr_of_arguments)
     current_arg_nr = current_arg_nr + 1
     call getarg_aeolus(current_arg_nr,arg)
     select case(trim(arg))
     case("-f")
        !  #[ handle -f option
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing filename after commandline argument: -f"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,InputFileName)
        print *,"Using InputFileName: "//trim(InputFileName)
        !  #]
     case("-var1")
        !  #[ handle -var1 option
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing varname after commandline option: -var1"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,name_var1)
        print *,"Using name_var1: "//trim(name_var1)
        !  #]
     case("-var2")
        !  #[ handle -var2 option
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing varname after commandline option: -var2"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,name_var2)
        print *,"Using name_var2: "//trim(name_var2)
        !  #]
     case("-gt")
        !  #[ handle -gt option
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing varname after commandline option: -gt"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,varname)
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing Min_Val after commandline option: -gt"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,txt_val)
        read(txt_val,*,err=777) Min_Val

        print *,"Using restriction for varname: "//trim(varname)//&
             " min. value = ",Min_Val
        call Restriction_List_AddLowerBound(restriction_list,varname,&
                                            Min_Val,action_dont_use)
        !  #]
     case("-lt")
        !  #[ handle -lt option
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing varname after commandline option: -lt"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,varname)
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing Max_Val after commandline option: -lt"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,txt_val)
        read(txt_val,*,err=777) Max_Val

        print *,"Using restriction for varname: "//trim(varname)//&
             " max. value = ",Max_Val
        call Restriction_List_AddUpperBound(restriction_list,varname,&
                                            Max_Val,action_dont_use)
        !  #]
     case("-r")
        !  #[ handle -r option
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing varname after commandline option: -r"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,varname)

        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing Min_Val after commandline option: -r"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,txt_val)
        read(txt_val,*,err=777) Min_Val

        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing Max_Val after commandline option: -r"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,txt_val)
        read(txt_val,*,err=777) Max_Val

        print *,"Using restriction for varname: "//trim(varname)//&
             " min. value = ",Min_Val," max. value = ",Max_Val
        call Restriction_List_AddRange(restriction_list,varname,&
                                       Min_Val,Max_Val,action_dont_use)
        !  #]
     case("-sgt")
        !  #[ handle -sgt option
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing varname after commandline option: -sgt"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,varname)
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing Min_Val after commandline option: -sgt"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,txt_val)
        read(txt_val,*,err=777) Min_Val

        print *,"Display info using restriction for varname: "//&
                trim(varname)//" min. value = ",Min_Val
        call Restriction_List_AddLowerBound(restriction_list,varname,&
                                            Min_Val,action_display_info)
        !  #]
     case("-slt")
        !  #[ handle -slt option
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing varname after commandline option: -slt"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,varname)
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing Max_Val after commandline option: -slt"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,txt_val)
        read(txt_val,*,err=777) Max_Val

        print *,"Display info using restriction for varname: "//&
                trim(varname)//" max. value = ",Max_Val
        call Restriction_List_AddUpperBound(restriction_list,varname,&
                                            Max_Val,action_display_info)
        !  #]
     case("-sr")
        !  #[ handle -sr option
        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing varname after commandline option: -sr"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,varname)

        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing Min_Val after commandline option: -sr"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,txt_val)
        read(txt_val,*,err=777) Min_Val

        current_arg_nr = current_arg_nr + 1
        if (current_arg_nr .gt. nr_of_arguments) then
           print *,"ERROR: missing Max_Val after commandline option: -sr"
           call PrintUsage
           call program_abort(error_cmdline_options,&
                              "PlotMieCoreAtmDBScanResult")
        end if
        call getarg_aeolus(current_arg_nr,txt_val)
        read(txt_val,*,err=777) Max_Val

        print *,"Display info using restriction for varname: "//&
             trim(varname)//" min. value = ",Min_Val," max. value = ",Max_Val
        call Restriction_List_AddRange(restriction_list,varname,&
                                       Min_Val,Max_Val,action_display_info)
        !  #]
     case("-cp")
        !  #[ handle -cp option
        print *,"Switching to contour plot mode"
        do_contour_plot = .true.
        !  #]
     case("-ZeroSymm")
        !  #[ handle -cp option
        print *,"Forcing axis symmetry around zero"
        ForceZeroSymm = .true.
        !  #]
     case default
        !  #[ handle unknown arguments
        print *,"ERROR: unknown commandline argument: "//trim(arg)
        call PrintUsage
        call program_abort(error_cmdline_options,"PlotMieCoreAtmDBScanResult")
        !  #]
     end select
     
  end do argloop

  call DynamicArray_SetVarNames(dyn_arr,name_var1,name_var2)

  ! test print
  call Restriction_List_Print(restriction_list)

  !  #]
  !  #[ read the input file
  fileunit = get_lun()
  open(unit=fileunit,file=InputFileName,status="old",&
       action="read",form="formatted",err=999)
  read(fileunit,"(a)",end=998) dummyline

  line_count = 0

  readloop: do
     read(fileunit,"(a)",end=111) line

     ! skip comment lines
     if (line(1:1) .eq. '#') then
        if (line(1:6) .eq. '#file:') commentline=line
        cycle
     end if
     
     call Convert_Line_to_Data(line,all_data)

     line_count = line_count+1

     var1 = GetVarByName(all_data,name_var1)
     var2 = GetVarByName(all_data,name_var2)

     call Restriction_List_Apply_All(restriction_list,all_data,&
                                     passed,display_info)

     ! store the data we wish to use
     if (passed) then
        call DynamicArray_AddItem(dyn_arr,line_count,var1,var2)
        count_accepted = count_accepted + 1
     else
        count_rejected = count_rejected + 1
     end if

     ! display the line of data, if requested
     if (display_info) then
        count_displayed = count_displayed + 1
        print *,"Data selected for display:"
        print *,trim(commentline)
        print *,"line = "//trim(line)
     end if

     cycle
111  exit readloop
  end do readloop
  ! close result file
  close(unit=fileunit)
  call free_lun(fileunit)
  print *,"line_count=",line_count
  print *,"accepted  data points: ",count_accepted
  print *,"rejected  data points: ",count_rejected
  print *,"displayed data points: ",count_displayed
  !  #]
  !  #[ convert dynamic to normal array

  ! DEBUG print
  !call DynamicArray_Print(dyn_arr)

  ! convert the dynamic array no normal arrays
  ! to allow the plotting module to use the data
  call DynamicArray_to_NormalArray(dyn_arr,x,y,n)

  !  #]
  !  #[ calc statistics
  Min_Val_x = minval(x)
  Max_Val_x = maxval(x)
  Min_Val_y = minval(y)
  Max_Val_y = maxval(y)
  
  if (ForceZeroSymm) then
     Max_Val_x = max(abs(Min_Val_x),abs(Max_Val_x))
     Min_Val_x = -Max_Val_x
     Max_Val_y = max(abs(Min_Val_y),abs(Max_Val_y))
     Min_Val_y = -Max_Val_y
  end if
  
  !  #]
  !  #[ apply binning to enable creating contour plots
  if (do_contour_plot) then
      call init_2D_bin(bin, &
                      NrSteps_x, Min_Val_x, Max_Val_x, &
                      NrSteps_y, Min_Val_y, Max_Val_y, &
                      error_flag,debug=.false.)
     DO i=1,n
        call add_to_2D_bin(bin,x(i),y(i))
     END DO
     !call print_2D_bin(bin)
  end if
  !  #]
  !  #[ plot and print the results

  ! init the plotting environment
  call gp_init_plot(gp,error_flag,output_type=output_type)
  if (error_flag .ne. no_error) goto 888

  if (do_contour_plot) then
     ! define some properties for this plot
     call gp_set_plot_property(gp,error_flag,&
          title=trim(name_var1)//" plotted against "//trim(name_var2),&
          xlabel=trim(name_var1), ylabel=trim(name_var2),&
          Shadeplot=.false.,&
          ContourPlot=.true.,&
          Nr_Contour_Levels=15,AddContourAtOne=.true.,&
          palette=gp_palette_white_blue)
     if (error_flag .ne. no_error) goto 888
  
     ! add the dataset to the plot
!  real(r8_), dimension(NrSteps_x) :: xbin_array 
!  real(r8_), dimension(NrSteps_y) :: ybin_array 
     DO i=1,NrSteps_x
        xbin_array(i) = bin%minval_x + bin%StepSize_x*(i-1)
     END DO
     DO i=1,NrSteps_y
        ybin_array(i) = bin%minval_y + bin%StepSize_y*(i-1)
     END DO
!stop 1
     call gp_add_3d_dataset(gp,&
          xbin_array,ybin_array,real(bin%data,r8_),error_flag,&
          name="",&
          linecolor=gp_color_blue,&
          linestyle=gp_line_full)
     if (error_flag .ne. no_error) goto 888
  else
     ! enlarge the range a bit to prevent points from 
     ! ending up at the axis lines
     xstep = 0.02_r8_*(Max_Val_x-Min_Val_x)
     ystep = 0.02_r8_*(Max_Val_y-Min_Val_y)
     Min_Val_x = Min_Val_x - xstep
     Max_Val_x = Max_Val_x + xstep
     Min_Val_y = Min_Val_y - ystep
     Max_Val_y = Max_Val_y + ystep

     ! define some properties for this plot
     call gp_set_plot_property(gp,error_flag,&
          title=trim(name_var1)//" plotted against "//trim(name_var2),&
          xlabel=trim(name_var1), ylabel=trim(name_var2),&
          xrange=(/Min_Val_x,Max_Val_x/),&
          yrange=(/Min_Val_y,Max_Val_y/))
     if (error_flag .ne. no_error) goto 888
  
     ! add the dataset to the plot
     call gp_add_dataset(gp,x,y,error_flag,&
          name="",&
          linecolor=gp_color_blue,&
          linestyle=gp_line_full,&
          datastyle=DataStyle_Points)
     if (error_flag .ne. no_error) goto 888
  end if

  ! create the plot and write it to a postscript file
  call gp_create_plot(gp,plot_filename,error_flag)
  if (error_flag .ne. no_error) goto 888

  ! done, clean-up the module
  call gp_close_plot(gp)

  !  #]
  !  #[ clean up
  call DynamicArray_Delete(dyn_arr)
  call Restriction_List_Delete(restriction_list)
  deallocate(dyn_arr)
  deallocate(x,y)
  deallocate(restriction_list)
  if (do_contour_plot) then
     call close_2D_bin(bin)
  end if
  !  #]
  !  #[ error handlers
  goto 222

777 print *,"ERROR in commandline handling:"
  print *,"could not convert string: ["//trim(txt_val)//"] to a real value"
  stop 1

888 print *,"ERROR reported by gnuplot_module ..."
  stop 1

998 print *,"ERROR: could not read dummy line from input file: "//&
         trim(InputFileName)
  print *,"dummyline = "//trim(dummyline)
  stop 1

999 print *,"ERROR: could not open input file: "//trim(InputFileName)
  stop 1

222 continue
  !  #]
contains
  !------------------------------------------------------
  subroutine PrintUsage
    !  #[
    implicit none
    print *,"Usage:"
    print *,"PlotMieCoreAtmDBScanResult -f <InputFilename>"
    print *,"      -var1 <variable for x axis>"
    print *,"      -var2 <variable for y axis>"
    print *,"      -gt <varname> Min_Val"
    print *,"      -lt <varname> Max_Val"
    print *,"      -r  <varname> Min_Val Max_Val"
    print *,"      -sgt <varname> Min_Val"
    print *,"      -slt <varname> Max_Val"
    print *,"      -sr  <varname> Min_Val Max_Val"
    print *,"      -cp"
    print *,"      -ZeroSymm"
    print *,""
    print *,"Possible variable names are:"
    print *,"    Windspeed_Error   [derived from input-output]"
    print *,"    FoundWindspeed    [mie core fit result]"
    print *,"    FWHM              [mie core fit result]"
    print *,"    ResErr            [mie core fit result]"
    print *,"    ValFlag           [mie core fit result]"
    print *,"    NumIt             [mie core fit result]"
    print *,"    LOS_Windspeed_Avg [simulation input]"
    print *,"    LOS_Wind_shear    [simulation input]"
    print *,"    beta_a_shear      [simulation input]"
    print *,"    Combined_shear    [beta_a_shear*LOS_Wind_shear]"
    print *,"    Altitude          [simulation input]"
    print *,"    BinNr             [simulation input]"
    print *,"    SNR               [derived from accd counts]"
    print *,"    PeakOverOffset    [derived from mie core fit result]"
    print *,"    Offset            [mie core fit result]"
    print *,"    PeakHeight        [mie core fit result]"
    print *,""
    print *,"Possible switches:"
    print *,"-var1/-var2: select which variable to use for the x/y axis"
    print *,"-gt:         discard all points that have a value of var"
    print *,"             below this Min_Val"
    print *,"-lt:         discard all points that have a value of var"
    print *,"             above this Min_Val"
    print *,"-r:          discard all points that are outside the"
    print *,"             range Min_Val-Max_Val"
    print *,"-sgt:        same as -gt but now don't select, but print"
    print *,"             some information"
    print *,"-slt:        same as -lt but now don't select, but print"
    print *,"             some information"
    print *,"-sr:         same as -r but now don't select, but print"
    print *,"             some information"
    print *,"-cp          do a contour plot"
    print *,"-ZeroSymm    enforce symmetry of the x,y ranges around zero"
    print *,""
  end subroutine PrintUsage
    !  #]
  !------------------------------------------------------
  !----- routines to handle the collected_data_type -----
  !------------------------------------------------------
  subroutine Convert_Line_to_Data(line,all_data)
    !  #[
    character(len=*), intent(in) :: line
    type(collected_data_type), intent(out) :: all_data

    ! these are written as integer/logical to the ascii file
    ! and will be converted to reals before storing in the data structure
    integer   :: obs_nr
    integer   :: bin_nr
    logical   :: ValFlag
    integer   :: NumIt 

    read(line,*,err=997,end=996) &
         obs_nr,              & ! observation number
         bin_nr,              & ! rangebin number
         all_data%alt_bottom, & ! bottom alt. for this rangebin
         all_data%alt_top,    & ! top alt. for this rangebin
         all_data%LOS_windspeed_top,    & ! derived from simulation input
         all_data%LOS_windspeed_bottom, & ! derived from simulation input
         all_data%LOS_windspeed_min,    & ! derived from simulation input
         all_data%LOS_windspeed_max,    & ! derived from simulation input
         all_data%LOS_windspeed_avg,    & ! derived from simulation input
         all_data%LOS_Wind_shear,       & ! derived from simulation input
         all_data%beta_a_top,    & ! derived from simulation input
         all_data%beta_a_bottom, & ! derived from simulation input
         all_data%beta_a_min,    & ! derived from simulation input
         all_data%beta_a_max,    & ! derived from simulation input
         all_data%beta_a_avg,    & ! derived from simulation input
         all_data%beta_a_shear,  & ! derived from simulation input
         all_data%PeakLoc,    & ! Mie Core output
         all_data%FWHM,       & ! Mie Core output
         all_data%Offset,     & ! Mie Core output
         all_data%OffsetSub,  & ! Mie Core output
         all_data%PeakHeight, & ! Mie Core output
         all_data%ResErr,     & ! Mie Core output
         ValFlag,             & ! Mie Core output
         NumIt,               & ! Mie Core output
         all_data%FoundWindSpeed, &  ! derived from Mie Core Output
         all_data%Windspeed_Error, & ! derived from Mie Core Output
         all_data%SNR
    
    all_data%obs_nr = real(obs_nr,r8_)
    all_data%bin_nr = real(bin_nr,r8_)
    all_data%NumIt  = real(NumIt,r8_)
    all_data%line   = line
    
    ! NOTE that the ValFlag contains the result of a quality check
    ! performed inside the MieCore algorithm
    ! This includes thresholds on:
    ! PeakHeightLoThresh = 0.9
    ! PeakHeightUpThresh = 1.6
    ! FWHMLoThresh       = 1.5
    ! FWHMUpThresh       = 2.5
    ! PeakLocThresh      = 1.0 [diff between peakloc and location of the 
    !                           accd maximum] 

    all_data%ValFlag = 0._r8_ ! assume false [=0]
    if (ValFlag) all_data%ValFlag = 1._r8_

    return
    
996 print *,"ERROR: could not decipher input line: "//&
            trim(line)
    print *,"It seems to have not enough numbers..."
    stop 1

997 print *,"ERROR: could not decipher input line: "//&
            trim(line)
    print *,"Maybe it has some stars in it due to wrong formatting ???"
    stop 1

  end subroutine Convert_Line_to_Data
    !  #]
  function GetVarByName(all_data,varname) result(var)
    !  #[
    character(len=*),          intent(in) :: varname
    type(collected_data_type), intent(in) :: all_data
    real(r8_)                             :: var ! result
    
    select case(varname)
    case("Windspeed_Error")
       var = all_data%Windspeed_Error
    case("LOS_Windspeed_Avg")
       var = all_data%LOS_Windspeed_Avg
    case("FoundWindspeed")
       var = all_data%FoundWindSpeed
    case("LOS_Wind_shear")
       var = all_data%LOS_Wind_shear
    case("beta_a_shear")
       var = all_data%beta_a_shear
    case("Combined_shear")
       var = all_data%LOS_Wind_shear*&
             all_data%beta_a_shear
    case("FWHM")
       var = all_data%FWHM
    case("ResErr")
       var = all_data%ResErr
    case("SNR")
       var = all_data%SNR
    case("ValFlag")
       var = all_data%ValFlag
    case("NumIt")
       var = all_data%NumIt
    case("Altitude")
       var = (all_data%alt_bottom+all_data%alt_top)/2._r8_
    case("BinNr")
       var = all_data%bin_nr
    case("PeakOverOffset")
       if (all_data%Offset > 0._r8_) then
          var = all_data%PeakHeight/all_data%Offset
       else
          var = 0._r8_
       end if
    case("Offset")
       var = all_data%Offset
    case("PeakHeight")
       var = all_data%PeakHeight
    case default
       print *,"ERROR: invalid value for varname: "//trim(varname)
       call PrintUsage()
       call program_abort(error_cmdline_options,"GetVarByName")
       stop 1
    end select

  end function GetVarByName
    !  #]
  !-----------------------------------------------------
  !----- routines to handle the dynamic array type -----
  !-----------------------------------------------------
  subroutine DynamicArray_Init(arr)
    !  #[
    type(dynamic_array), pointer :: arr ! result

    arr%nr_of_items = 0
    nullify(arr%first_item)
    nullify(arr%last_item)
    arr%name_var1 = ""
    arr%name_var2 = ""

  end subroutine DynamicArray_Init
    !  #]
  subroutine DynamicArray_SetVarNames(arr,name_var1,name_var2)
    !  #[
    type(dynamic_array), pointer :: arr ! modified
    character(len=*), intent(in) :: name_var1 ! input
    character(len=*), intent(in) :: name_var2 ! input

    arr%name_var1 = name_var1
    arr%name_var2 = name_var2

  end subroutine DynamicArray_SetVarNames
    !  #]
  subroutine DynamicArray_AddItem(arr,n,var1,var2)
    !  #[
    type(dynamic_array), pointer :: arr ! modified
    integer,   intent(in) :: n    ! data to be stored
    real(r8_), intent(in) :: var1 ! data to be stored
    real(r8_), intent(in) :: var2 ! data to be stored

    ! local variables
    type(dynamic_array_item), pointer :: arr_item
    
    nullify(arr_item)

    ! allocate a new array item and fill it
    allocate(arr_item)
    call DynamicArrayItem_Init(arr_item)
    call DynamicArrayItem_Fill(arr_item,n,var1,var2)

    ! link it to the DynArr datastructure using the linked-list method
    if (.not. associated(arr%first_item)) &
         arr%first_item => arr_item

    if (associated(arr%last_item)) then
       ! ok, this is not the first element, so let the previous
       ! element point to this one
       arr%last_item%next_item => arr_item
    end if

    arr%last_item => arr_item

    arr%nr_of_items = arr%nr_of_items + 1

  end subroutine DynamicArray_AddItem
    !  #]
  subroutine DynamicArray_Delete(arr)
    !  #[
    type(dynamic_array), pointer :: arr ! deleted !
    
    ! local variables
    type(dynamic_array_item), pointer :: this_item
    type(dynamic_array_item), pointer :: next_item

    nullify(this_item,next_item)

    this_item => arr%first_item
    do while (associated(this_item))
       ! keep a pointer to the next item to be able to proceed
       next_item => this_item%next_item
       ! delete this item
       deallocate(this_item)
       ! move on to the next one
       this_item => next_item
    end do

  end subroutine DynamicArray_Delete
    !  #]
  subroutine DynamicArray_Print(arr)
    !  #[
    type(dynamic_array), pointer :: arr ! input
    
    ! local variables
    type(dynamic_array_item), pointer :: this_item

    nullify(this_item)

    print *,"DynamicArray_Print:"

    this_item => arr%first_item
    do while (associated(this_item))
       ! print this item
       call DynamicArrayItem_Print(this_item,&
            name_var1=arr%name_var1,&
            name_var2=arr%name_var2)
       ! move on to the next one
       this_item => this_item%next_item
    end do

  end subroutine DynamicArray_Print
    !  #]
  function DynamicArray_GetNumItems(arr) result(nr_of_items)
    !  #[
    type(dynamic_array), pointer :: arr ! input
    integer :: nr_of_items ! result

    nr_of_items = arr%nr_of_items

  end function DynamicArray_GetNumItems
    !  #]
  subroutine DynamicArray_to_NormalArray(arr,x,y,nr_of_items)
    !  #[
    type(dynamic_array), pointer     :: arr         ! input
    real(r8_), dimension(:), pointer :: x,y         ! result
    integer, intent(out)             :: nr_of_items ! result

    ! local variables
    type(dynamic_array_item), pointer :: this_item
    real(r8_) :: var1,var2
    integer   :: i,count

    nullify(this_item)

    nr_of_items = arr%nr_of_items
    print *,"arraysize = ",n

    allocate(x(nr_of_items),y(nr_of_items))
    x(:) = 0._r8_
    y(:) = 0._r8_
    i=0

    this_item => arr%first_item
    do while (associated(this_item))
       i=i+1
       ! get the data
       call DynamicArrayItem_Get(this_item,count,var1,var2)
       x(i) = var1
       y(i) = var2
       ! move on to the next one
       this_item => this_item%next_item
    end do

  end subroutine DynamicArray_to_NormalArray
    !  #]
  !----------------------------------------------------------
  !----- routines to handle the dynamic array item type -----
  !----------------------------------------------------------
  subroutine DynamicArrayItem_Init(arr_item)
    !  #[
    type(dynamic_array_item), pointer :: arr_item ! result

    arr_item%counter=0
    arr_item%var1 = missing_indicator_real
    arr_item%var2 = missing_indicator_real
    nullify(arr_item%next_item)

  end subroutine DynamicArrayItem_Init
    !  #]
  subroutine DynamicArrayItem_Fill(arr_item,n,var1,var2)
    !  #[
    type(dynamic_array_item), pointer :: arr_item ! result
    integer,   intent(in) :: n    ! data to be stored
    real(r8_), intent(in) :: var1 ! data to be stored
    real(r8_), intent(in) :: var2 ! data to be stored

    arr_item%counter=n
    arr_item%var1 = var1
    arr_item%var2 = var2

  end subroutine DynamicArrayItem_Fill
    !  #]
  subroutine DynamicArrayItem_Get(arr_item,n,var1,var2)
    !  #[
    type(dynamic_array_item), pointer :: arr_item ! input
    integer,   intent(out) :: n    ! requested data
    real(r8_), intent(out) :: var1 ! requested data
    real(r8_), intent(out) :: var2 ! requested data

    n    = arr_item%counter
    var1 = arr_item%var1
    var2 = arr_item%var2

  end subroutine DynamicArrayItem_Get
    !  #]
  subroutine DynamicArrayItem_Print(arr_item,name_var1,name_var2)
    !  #[
    type(dynamic_array_item), pointer :: arr_item ! input
    character(len=*), intent(in) :: name_var1 ! input
    character(len=*), intent(in) :: name_var2 ! input

    print *,"n = ",arr_item%counter,&
         " "//trim(name_var1)//" = ",arr_item%var1,&
         " "//trim(name_var2)//" = ",arr_item%var2

  end subroutine DynamicArrayItem_Print
    !  #]
  !--------------------------------------------------------
  !----- routines to handle the restriction list type -----
  !--------------------------------------------------------
  subroutine Restriction_List_Init(restriction_list)
    !  #[
    type(restriction_list_type), pointer :: restriction_list ! output

    restriction_list%nr_of_restrictions = 0
    nullify(restriction_list%first_restriction)
    nullify(restriction_list%last_restriction)

  end subroutine Restriction_List_Init
    !  #]
  subroutine Restriction_List_Add(restriction_list,restriction)
    !  #[
    type(restriction_list_type), pointer :: restriction_list ! modified
    type(restriction_type),      pointer :: restriction      ! input

    ! add the restriction to the linked list
    if (.not. associated(restriction_list%first_restriction)) &
         restriction_list%first_restriction => restriction

    if (associated(restriction_list%last_restriction)) then
       ! ok, this is not the first element, so let the previous
       ! element point to this one
       restriction_list%last_restriction%next_restriction => restriction
    end if

    restriction_list%last_restriction => restriction

    restriction_list%nr_of_restrictions = &
         restriction_list%nr_of_restrictions + 1

  end subroutine Restriction_List_Add
    !  #]
  subroutine Restriction_List_AddLowerBound(restriction_list,varname,&
                                            Min_Val,action)
    !  #[
    type(restriction_list_type),   pointer    :: restriction_list ! modified
    character(len=maxlen_varname), intent(in) :: varname ! input
    real(r8_),                     intent(in) :: Min_Val  ! input
    integer,                       intent(in) :: action  ! input

    ! local variables
    type(restriction_type), pointer :: restriction

    nullify(restriction)
    allocate(restriction)

    ! fill the new restriction
    restriction%varname           = varname
    restriction%min_allowed_value = Min_Val
    restriction%max_allowed_value = missing_indicator_real
    restriction%action            = action
    nullify(restriction%next_restriction)

    ! add the next restriction to the linked list
    call Restriction_List_Add(restriction_list,restriction)

  end subroutine Restriction_List_AddLowerBound
    !  #]
  subroutine Restriction_List_AddUpperBound(restriction_list,varname,&
                                            Max_Val,action)
    !  #[
    type(restriction_list_type),   pointer    :: restriction_list ! modified
    character(len=maxlen_varname), intent(in) :: varname ! input
    real(r8_),                     intent(in) :: Max_Val  ! input
    integer,                       intent(in) :: action  ! input

    ! local variables
    type(restriction_type), pointer :: restriction

    nullify(restriction)
    allocate(restriction)

    ! fill the new restriction
    restriction%varname           = varname
    restriction%min_allowed_value = missing_indicator_real
    restriction%max_allowed_value = Max_Val
    restriction%action            = action
    nullify(restriction%next_restriction)

    ! add the next restriction to the linked list
    call Restriction_List_Add(restriction_list,restriction)

  end subroutine Restriction_List_AddUpperBound
    !  #]
  subroutine Restriction_List_AddRange(restriction_list,varname,&
                                       Min_Val,Max_Val,action)
    !  #[
    type(restriction_list_type),   pointer :: restriction_list ! modified
    character(len=maxlen_varname), intent(in) :: varname ! input
    real(r8_),                     intent(in) :: Min_Val  ! input
    real(r8_),                     intent(in) :: Max_Val  ! input
    integer,                       intent(in) :: action  ! input

    ! local variables
    type(restriction_type), pointer :: restriction

    nullify(restriction)
    allocate(restriction)

    ! fill the new restriction
    restriction%varname           = varname
    restriction%min_allowed_value = Min_Val
    restriction%max_allowed_value = Max_Val
    restriction%action            = action
    nullify(restriction%next_restriction)

    ! add the next restriction to the linked list
    call Restriction_List_Add(restriction_list,restriction)

  end subroutine Restriction_List_AddRange
    !  #]
  subroutine Restriction_List_Print(restriction_list)
    !  #[
    type(restriction_list_type), pointer :: restriction_list ! input
    
    ! local variables
    type(restriction_type), pointer :: this_restriction
    character(len=50) :: action_txt

    nullify(this_restriction)

    print *,"Restriction_List:"
    this_restriction => restriction_list%first_restriction
    do while (associated(this_restriction))
       ! print this restriction
       select case(this_restriction%action)
       case(action_dont_use)
          action_txt = "dont_use"
       case(action_display_info)
          action_txt = "display_info"
       case default
          action_txt = "undefined"
       end select

       print *,"varname = ["//trim(this_restriction%varname)//"] "//&
            " Min_Val=",this_restriction%min_allowed_value,&
            " Max_Val=",this_restriction%max_allowed_value,&
            " action = ",trim(action_txt)

       ! move on to the next one
       this_restriction => this_restriction%next_restriction
    end do

  end subroutine Restriction_List_Print
    !  #]
  subroutine Restriction_List_Delete(restriction_list)
    !  #[
    type(restriction_list_type), pointer :: restriction_list ! deleted
    
    ! local variables
    type(restriction_type), pointer :: this_restriction
    type(restriction_type), pointer :: next_restriction

    nullify(this_restriction,next_restriction)

    this_restriction => restriction_list%first_restriction
    do while (associated(this_restriction))
       ! keep a pointer to the next item to be able to proceed
       next_restriction => this_restriction%next_restriction
       ! delete this item
       deallocate(this_restriction)
       ! move on to the next one
       this_restriction => next_restriction
    end do

  end subroutine Restriction_List_Delete
    !  #]
  subroutine Restriction_List_Apply_All(restriction_list,all_data,&
                                        passed,display_info)
    !  #[
    type(restriction_list_type), pointer     :: restriction_list ! input
    type(collected_data_type),   intent(in)  :: all_data         ! input
    logical,                     intent(out) :: passed           ! result
    logical,                     intent(out) :: display_info     ! result
    
    ! local variables
    type(restriction_type), pointer :: this_restriction
    real(r8_)                       :: var
    logical                         :: tmp_display_info
    logical                         :: display_action_found

    nullify(this_restriction)
    
    ! data is passed by default
    passed       = .true.

    ! default is to display nothing, if no display commands are present
    display_info = .false.

    ! init temporary variables
    tmp_display_info     = .true.
    display_action_found = .false.

    this_restriction => restriction_list%first_restriction
    do while (associated(this_restriction))

       ! get the variable value associated with this restriction
       var = GetVarByName(all_data,this_restriction%varname)
       if (this_restriction%action .eq. action_display_info) &
            display_action_found = .true.

       ! apply this restriction
       if (.not. missing_real(this_restriction%min_allowed_value)) then
          if (var .lt. this_restriction%min_allowed_value) then
             select case(this_restriction%action)
             case(action_dont_use) 
                passed = .false.
             case(action_display_info)
                tmp_display_info     = .false.
             case default
                print *,"ERROR in case statement: unknown action"
                stop 1
             end select
          end if
       end if

       if (.not. missing_real(this_restriction%max_allowed_value)) then
          if (var .gt. this_restriction%max_allowed_value) then
             select case(this_restriction%action)
             case(action_dont_use) 
                passed = .false.
             case(action_display_info)
                tmp_display_info     = .false.
             case default
                print *,"ERROR in case statement: unknown action"
                stop 1
             end select
          end if
       end if

       ! move on to the next one
       this_restriction => this_restriction%next_restriction
    end do

    if (display_action_found) then
       if (tmp_display_info) display_info=.true.
    end if

  end subroutine Restriction_List_Apply_All
    !  #]
  !------------------------------------------------------
end program PlotMieCoreAtmDBScanResult
