module bufr_l2b_wind
  !  #[ Documentation
  !
  ! a module to define, encode and decode the l2b wind items 
  ! Implemented according to the definition in:
  !    AE-TN-ECMWF-L2BP-0072-TEMPLATE_20080229_BufrDefn_Iss1.1.pdf
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 11-Aug-2009 J. de Kloe  Initial version
  ! 12-Aug-2009 J. de Kloe  In working order now
  !
  !  #]
  !  #[ modules used
  use bufrwrapper, only: BufrMessageType, AddBufrDescriptor, &
                         fill_one_element
  use ErrorHandler, only: no_error
  use Numerics, only : r8_ !, missing_indicator_real !, missing_real

  ! ADM specific entries
  USE adm_bufr_descr_codes, only: &
       ADM_data_section                    ! 017002

  use bufr_ee_code_tables, only: BCODE_DATA_WV

  use bufr_l2b_mie_mds, only: bufr_fill_l2b_mie_mds, &
       def_descr_list_l2b_mie_mds, get_num_descr_l2b_mie_mds

  use bufr_l2b_rayleigh_mds, only: bufr_fill_l2b_rayleigh_mds, &
       def_descr_list_l2b_ray_mds, get_num_descr_l2b_ray_mds

  use l2b_mie_mds, only: L2B_Mie_MDS_type, Mie_Profile_type
  use l2b_rayleigh_mds, only: L2B_Rayleigh_MDS_type, Rayleigh_Profile_type

  !  #]
  !  #[ variables and parameters
  implicit none
  !  #]
contains
  !--------
  function get_num_descr_l2b_wind(max_num_profiles, num_rangebins) &
                                 result(num_descr)
    !  #[
    integer, intent(in) :: max_num_profiles
    integer, intent(in) :: num_rangebins
    integer             :: num_descr

    ! after descriptor expansion !
    num_descr = 1 + &
         get_num_descr_l2b_mie_mds(max_num_profiles,num_rangebins) + &
         get_num_descr_l2b_ray_mds(max_num_profiles,num_rangebins) 

  end function get_num_descr_l2b_wind
    !  #]
  subroutine define_descr_list_l2b_wind(BufrMsg, max_num_profiles,&
                                        num_rangebins, num_defined_descr, &
                                        error_flag)
    !  #[
    type(BufrMessageType), intent(inout) :: BufrMsg
    integer,               intent(in)    :: max_num_profiles
    integer,               intent(in)    :: num_rangebins
    integer,               intent(out)   :: num_defined_descr
    integer,               intent(out)   :: error_flag

    ! local variables
    integer :: num_descr

        ! init
    error_flag = no_error
    num_defined_descr = 0

    print *,"defining descriptor list for L2B wind section"

    ! ADM DATA SECTION TYPE WHICH FOLLOWS [CODE TABLE 017002]
    call AddBufrDescriptor(BufrMsg,ADM_data_section,error_flag)
    if (error_flag .ne. no_error) return

    num_defined_descr = 1

    ! define L2B Mie winds
    call def_descr_list_l2b_mie_mds(BufrMsg, max_num_profiles,&
                                    num_rangebins, num_descr, &
                                    error_flag)
    if (error_flag .ne. no_error) return

    num_defined_descr = num_defined_descr + num_descr

    ! define L2B Rayleigh winds
    call def_descr_list_l2b_ray_mds(BufrMsg, max_num_profiles,&
                                    num_rangebins, num_descr, &
                                    error_flag)
    if (error_flag .ne. no_error) return

    num_defined_descr = num_defined_descr + num_descr

    !print *,"num_defined_descr = ",num_defined_descr
    !print *,"get() result: ",get_num_descr_l2b_wind(max_num_profiles,&
    !                                                num_rangebins)
    !stop 1

  end subroutine define_descr_list_l2b_wind
    !  #]
  subroutine bufr_fill_l2b_wind(BufrMsg, &
                                L2B_Mie_MDS,&
                                L2B_Rayleigh_MDS, max_num_profiles,&
                                num_rangebins, error_flag, &
                                workaround_zero_rho)
    !  #[
    type(BufrMessageType),       intent(inout) :: BufrMsg
    type(L2B_Mie_MDS_type),      intent(in)    :: L2B_Mie_MDS
    type(L2B_Rayleigh_MDS_type), intent(in)    :: L2B_Rayleigh_MDS
    integer,                     intent(in)    :: max_num_profiles
    integer,                     intent(in)    :: num_rangebins
    integer,                     intent(out)   :: error_flag
    logical, optional,           intent(in)    :: workaround_zero_rho

    ! local variable
    real(r8_) :: val

    ! init
    error_flag = no_error

    print *,"*** filling Wind section ***"

    val = real(BCODE_DATA_WV,r8_)
    call fill_one_element(BufrMsg, val, ADM_data_section, "ADM_data_section", &
                          error_flag)
    if (error_flag .ne. no_error) return

    call bufr_fill_l2b_mie_mds(BufrMsg, L2B_Mie_MDS, &
                               max_num_profiles, num_rangebins, &
                               error_flag)
    if (error_flag .ne. no_error) return

    call bufr_fill_l2b_rayleigh_mds(BufrMsg, L2B_Rayleigh_MDS, &
                                    max_num_profiles, num_rangebins, &
                                    error_flag,workaround_zero_rho)
    if (error_flag .ne. no_error) return

  end subroutine bufr_fill_l2b_wind
    !  #]
  !--------  
end module bufr_l2b_wind
