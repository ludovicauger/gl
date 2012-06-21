  MODULE DECO_BUFR_SSMI

  USE MOD_RAD_BIAS_1C

  CONTAINS

    FUNCTION UNBUFR_BIAS(rad_start,rad_end,        &
                         bias_start,bias_end,      &
                         dev_start,dev_end,        &
                         an_dev_start,an_dev_end,  &
                         pland,ptskin,pt2m,vals)

    IMPLICIT NONE

    TYPE(BIAS) :: UNBUFR_BIAS

    INTEGER, INTENT(IN) :: rad_start,rad_end,bias_start,bias_end,  &
                           dev_start,dev_end,an_dev_start,an_dev_end
    INTEGER, INTENT(IN) :: pland,ptskin,pt2m

    REAL, INTENT(IN) :: vals(:)

    unbufr_bias%n_header = end_header - start_header + 1
    unbufr_bias%header(1)= vals(1+6)
    unbufr_bias%header(2)= vals( 5+6)
    unbufr_bias%header(3)= vals( 6+6)
    unbufr_bias%header(4)= vals( 7+6)
    unbufr_bias%header(5)= vals( 8+6)
    unbufr_bias%header(6)= vals( 9+6)
    unbufr_bias%header(7)= vals(10+6)
    unbufr_bias%header(8)= vals(11+6)
    unbufr_bias%header(9)= vals(12+6)
    unbufr_bias%header(13)= vals( 4+6)/5+1
    if(NINT(vals(pland)) == 5)unbufr_bias%header(20)= 0
    if(NINT(vals(pland)) == 0)unbufr_bias%header(20)= 1
    unbufr_bias%sat_no = NINT(unbufr_bias%header(1))
    unbufr_bias%header(12)= 32          
    if(unbufr_bias%header(20) == 0)unbufr_bias%header(12)=32
    unbufr_bias%year   = NINT(unbufr_bias%header(2))
    unbufr_bias%month  = NINT(unbufr_bias%header(3))
    unbufr_bias%day    = NINT(unbufr_bias%header(4))
    unbufr_bias%hour   = NINT(unbufr_bias%header(5))
    unbufr_bias%min    = NINT(unbufr_bias%header(6))
    unbufr_bias%sec    = NINT(unbufr_bias%header(7))

    unbufr_bias%lat    = unbufr_bias%header(8)
    unbufr_bias%long   = unbufr_bias%header(9)


    unbufr_bias%proc_flag = NINT(unbufr_bias%header(12))                            
    unbufr_bias%scan_pos  = NINT(unbufr_bias%header(13))
    unbufr_bias%land      = NINT(unbufr_bias%header(20))

!   Add (undo) previous bias correction on radiances and deviations.

    unbufr_bias%n_channels = rad_end - rad_start + 1
    unbufr_bias%brig_temp(1:unbufr_bias%n_channels) = vals(rad_start:rad_end)
    unbufr_bias%deviation(1:unbufr_bias%n_channels) = -1*(vals(dev_start:dev_end) &
                                                     -vals(bias_start:bias_end))
    unbufr_bias%an_deviation(1:unbufr_bias%n_channels) =-1*(  vals(an_dev_start:an_dev_end) &
                                                     -vals(bias_start:bias_end))
    unbufr_bias%bias_corr(1:unbufr_bias%n_channels) = vals(bias_start:bias_end) 
                                                      
!    print * ,'bias_start:bias_end ',bias_start,bias_end
!    print * , vals(bias_start:bias_end)

    unbufr_bias%n_temp_levels = 3
    unbufr_bias%temp_levels(1:unbufr_bias%n_temp_levels) = 0.
    unbufr_bias%P_surf = 1000.
    unbufr_bias%mod_dry(1:unbufr_bias%n_temp_levels) = 0.
    unbufr_bias%T2m =vals(pt2m)  
    unbufr_bias%T_skin =vals(ptskin) 

    unbufr_bias%n_hum_levels = 3
    unbufr_bias%hum_levels(1:unbufr_bias%n_hum_levels) = 0.
    unbufr_bias%mod_hum(1:unbufr_bias%n_hum_levels) = 0.
    unbufr_bias%Q2m = 0.                   
    unbufr_bias%sensor     = 5

!   unbufr_bias%dvar1_iter = 0
    unbufr_bias%dvar1_error = 0

    RETURN
    END FUNCTION UNBUFR_BIAS

  END MODULE DECO_BUFR_SSMI

