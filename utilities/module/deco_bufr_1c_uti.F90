  MODULE DECO_BUFR_1C_UTI

  USE RAD_BIAS_1C_UTI

  CONTAINS

    FUNCTION UNBUFR_BIAS(rad_start,rad_end,      &
                         bias_start,bias_end,    &
                         dev_start,dev_end,      &
                         an_dev_start,an_dev_end,&
                         pland,pelev,ptskin,pt2m,&
                         psecon,psecoff,         vals)

    IMPLICIT NONE

    TYPE(BIAS) :: UNBUFR_BIAS

    INTEGER, INTENT(IN) :: rad_start,rad_end,bias_start,bias_end,dev_start,dev_end
    INTEGER, INTENT(IN) :: pland,pelev,ptskin,pt2m,an_dev_start,an_dev_end,psecon,psecoff

    REAL, INTENT(IN) :: vals(:)

    unbufr_bias%n_header = end_header - start_header + 1
    unbufr_bias%header(1:unbufr_bias%n_header)=0.
    unbufr_bias%header(1)= vals(7+6)
    unbufr_bias%header(2)= vals(16+6)
    unbufr_bias%header(3)= vals(17+6)
    unbufr_bias%header(4)= vals(18+6)
    unbufr_bias%header(5)= vals(19+6)
    unbufr_bias%header(6)= vals(20+6)
    unbufr_bias%header(7)= vals(21+6)
    unbufr_bias%header(8)= vals(22+6)
    unbufr_bias%header(9)= vals(23+6)
    unbufr_bias%header(13)= vals(12+6)
    if(NINT(vals(pland)) == 1)unbufr_bias%header(20)= 0
    if(NINT(vals(pland)) == 0)unbufr_bias%header(20)= 1
    unbufr_bias%header(21)= vals(pelev)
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
    unbufr_bias%deviation(1:unbufr_bias%n_channels) = vals(dev_start:dev_end) &
                                                    + vals(bias_start:bias_end)
    unbufr_bias%an_deviation(1:unbufr_bias%n_channels) = vals(an_dev_start:an_dev_end) &
                                                    + vals(bias_start:bias_end)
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

    unbufr_bias%sensor     =vals(8+6) 
    unbufr_bias%dvar1_error = 0

!   get additional bias section information              
    if (psecoff-psecon+1 .ne. max_bias_section) then
      write(6,*) 'Pb with bias_section size'
      stop
    endif
    unbufr_bias%bias_section(1:max_bias_section)=vals(psecon:psecoff)

    RETURN
    END FUNCTION UNBUFR_BIAS

  END MODULE DECO_BUFR_1C_UTI
