program rttov_scatt_make_coef

! Copyright:
!    This software was developed within the context of
!    the EUMETSAT Satellite Application Facility on
!    Numerical Weather Prediction (NWP SAF), under the
!    Cooperation Agreement dated 25 November 1998, between
!    EUMETSAT and the Met Office, UK, by one or more partners
!    within the NWP SAF. The partners in the NWP SAF are
!    the Met Office, ECMWF, KNMI and MeteoFrance.
!
!    Copyright 2002, EUMETSAT, All Rights Reserved.

! Description:
! Main program for generating tables of scattering coefficients for use with RTTOV.
! Mie theory is used (spherical particles are assumed), with the delta approximation to account
! for the two stream solution of the rttovscatt radiative transfer model.
! Coefficients (extinction coefficient, single scattering albedo and asymmetry parameter)
! are generated for each of 14 instruments
! 1:SMOS, 2:AMSR, 3:SSM/I, 4:TMI, 5:SSMIS, 6:AMSU-A, 7:AMSU-B, 8:MHS, 9:WINDSAT, 10:EGPM, 11:NAST-M, 12:PR, 13:DPR, 14:CR
! at 70 temperatures, 401 water contents, and 100 particle diameters. 
! These tables are then read into rttovscatt
! (available with RTTOV version 9 onwards) in the subrouting rttov_readscattcoeffs.F90.
! 
! for more details on the instruments see channels.dat_all
!
! The code is set up to generate the coefficients for different types of hydrometeor:
!
! EITHER snow and ice OR total ice are then used in rttovscatt using the "use_totalice" flag
! in rttovscatt_test.F90.
! 

! Method:
! 

! Current Code Owner: SAF NWP

! History:
! Version   Date        Comment
! -------   ----        -------
!           04/09/2008   transferred to fcm (Amy Doherty)
!   1.2     23/04/2009   changed field PSD treatement to Field '07 instead of Field '05
!                        giving choice between tropical and mid latitude regime (Amy Doherty)
!   1.3     12/03/2010   Optimisation and restructuring (Alan Geer)

!**************************************************************************

use parkind1, only: jprb, jpim, jplm

use mod_mie, only: n_temp, n_type, n_lwc, n_dia, &
                  pi, density_air, density_ice, cm2km,&
                  i_totalice, temp_offset, &
                  i_snow, i_graupel, i_aggregate, get_lwc, lmax

implicit none

real (kind=jprb)    :: f_ghz, fc_ghz, df_ghz
real (kind=jprb)    :: temp, lwc
real (kind=jprb)    :: perm_re, perm_im
real (kind=jprb)    :: wavelength, znorm
real (kind=jprb)    :: ext, sct, asm, bsct
integer (kind=jpim) :: i_freq, j_freq, i_type, i_mtype, i_temp, i_lwc, i_dia, n_band, i_band
integer (kind=jpim) :: n_freq, n_sensor
integer (kind=jpim) :: dens, psd
complex (kind=jprb) :: k, perm_wat
logical (kind=jplm) :: ll_melt, ll_dsd
character :: regime
character (len=lmax) :: cin
!
integer (kind=jpim) :: m_type 
integer (kind=jpim), allocatable, dimension (:) :: id_type 

real (kind=jprb), dimension (:,:,:,:), allocatable :: ext_tab    , ssa_tab    , asm_tab    , zef_tab
real (kind=jprb), dimension (n_type,n_temp,n_lwc)  :: ext_tab_bnd, ssa_tab_bnd, asm_tab_bnd, zef_tab_bnd

!* Interface blocks
#include "convert_mietable.intfb.h"
#include "mie_one_wc.intfb.h"
#include "perm_water.intfb.h"

!*Open input file
open (10, file = './channels.dat', status = 'old')

do ! Find header
  read (10,*) cin
  if ( trim(cin) == 'HEADER' ) exit
enddo
read (10,*) cin
read (10,*) cin
read (10,*) n_freq
read (10,*) n_sensor
read (10,*) m_type 
allocate(id_type(m_type))
read (10,*) id_type 
read (10,*) cin
read (10,*) cin
read (10,*) ll_melt 
read (10,*) cin
read (10,*) cin
read (10,*) cin
read (10,*) cin
read (10,*) ll_dsd
read (10,*) cin
read (10,*) dens
read (10,*) psd
read (10,*) regime

allocate (ext_tab(n_freq,n_type,n_temp,n_lwc)) 
allocate (ssa_tab(n_freq,n_type,n_temp,n_lwc)) 
allocate (asm_tab(n_freq,n_type,n_temp,n_lwc))
allocate (zef_tab(n_freq,n_type,n_temp,n_lwc))

do ! Find frequencies
  read (10,*) cin
  if ( trim(cin) == 'FREQUENCIES' ) exit
enddo
read (10,*) cin

! loop (1) over frequencies 
do i_freq = 1, n_freq

  ! read in from channels.dat
  read (10,*) j_freq, fc_ghz, n_band, df_ghz
   
  ssa_tab_bnd (:,:,:) = 0.0_jprb
  ext_tab_bnd (:,:,:) = 0.0_jprb
  asm_tab_bnd (:,:,:) = 0.0_jprb
  zef_tab_bnd (:,:,:) = 0.0_jprb
   
  !* radar reflectivity norm. factor
  wavelength = 29.997_jprb / fc_ghz  
  call perm_water (fc_ghz, 273.0_jprb, perm_re, perm_im)
  perm_wat = cmplx (perm_re, perm_im, jprb)
  k        = (perm_wat - 1.0_jprb) / (perm_wat + 2.0_jprb)
  znorm    = 1.0e+12 * wavelength ** 4.0_jprb / (pi ** 5.0_jprb * abs (k) ** 2.0_jprb)

  !  loop (2) over bands
  do i_band = 1, n_band 

    ! if the instrument channel has side bands calculate freqs of these based on info read in from channels.dat
    ! then calculate the scattering coefs for each band add them together and divide by number of bands to get
    ! coefs for channel.
    if (n_band > 1) then
      f_ghz = fc_ghz + (2 * i_band - 3) * df_ghz
    else
      f_ghz = fc_ghz
    end if

    ! loop (3) over hydrometeor types 
    do i_mtype = 1, m_type
      i_type = id_type(i_mtype)

      write(*,*) i_freq, ' freq of ', n_freq, ';', i_band, ' band of ', n_band, ';', i_type, ' type of ', n_type
      
      ! loop (4) over temperatures 
      do i_temp = 1, n_temp

        temp = temp_offset(i_type) + i_temp

        !$OMP PARALLEL DO PRIVATE( lwc, ext, sct, asm, bsct ) 
        do i_lwc = 1, n_lwc

          lwc = get_lwc(i_lwc)

          call mie_one_wc( lwc, temp, wavelength, f_ghz, i_type, psd, dens, regime, &
            & (ll_melt .and. i_temp == 70), ll_dsd, ext, sct, asm, bsct)

          ssa_tab_bnd (i_type,i_temp,i_lwc) = ssa_tab_bnd (i_type,i_temp,i_lwc) + sct / ext 
          ext_tab_bnd (i_type,i_temp,i_lwc) = ext_tab_bnd (i_type,i_temp,i_lwc) + ext * cm2km
          asm_tab_bnd (i_type,i_temp,i_lwc) = asm_tab_bnd (i_type,i_temp,i_lwc) + asm
          zef_tab_bnd (i_type,i_temp,i_lwc) = zef_tab_bnd (i_type,i_temp,i_lwc) + bsct
 
        end do 
        !$OMP END PARALLEL DO 

      end do !(4)

    end do !(3)

    write (*,*) ' Side-band Frequency: ', f_ghz
  end do !(2)
  ssa_tab (i_freq,:,:,:) =  ssa_tab_bnd (:,:,:) / n_band
  ext_tab (i_freq,:,:,:) =  ext_tab_bnd (:,:,:) / n_band
  asm_tab (i_freq,:,:,:) =  asm_tab_bnd (:,:,:) / n_band
  zef_tab (i_freq,:,:,:) =  10.0_jprb * log10 (znorm * zef_tab_bnd (:,:,:) / n_band)

   
  write (*,*) ' Center Frequency: ', fc_ghz 
end do !(1)

close(10)

call convert_mietable( ext_tab, ssa_tab, asm_tab, dens, psd, regime )

deallocate(asm_tab)
deallocate(ssa_tab)
deallocate(ext_tab)
deallocate(zef_tab)

stop
end program rttov_scatt_make_coef
