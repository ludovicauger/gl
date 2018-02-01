SUBROUTINE RTL_HOP_2D_AD(YDGP5,ROBHDR,SATHDR, &
                       & KMXRAD,KNRAD,KOBSTYPE,&
                       & YDLIMBGRP,PICHAN,PITAN,PXPP,YDGP_AD)


!**** *RTL_HOP_2D_AD* - Top level observation operator for RTLIMB (adjoint)

!     N. BORMANN              ECMWF          08/07/05

!     PURPOSE
!     -------
!        Treats one set of observations, performing the following tasks:
!     1. Interpolate to fixed pressure levels.
!     2. Call radiative transfer model

!**   INTERFACE
!     ---------
!        *CALL* *RTL_HOP_2D_AD(KDLEN,KLEN,KHORIZ,KMXRAD,KNRAD,KOBSTYPE,     &
!          & YDLIMBGRP,PICHAN,PITAN,POROG5,                                 &
!          & PPRESH, PPRESF, PPXP, PPXPD,  PUF, PVF,   PTF,   PQF, PO3F,    &
!          & PCLWF,  PCIWF,  PCCF, PTSTAR, PT0, PLNPR, PALPH,               &
!          & PPRESH5,PPRESF5,PPXP5,PPXPD5, PUF5,PVF5,  PTF5,  PQF5,PO3F5,   &
!          & PCLWF5, PCIWF5, PCCF5,PTSTAR5,PT05,PLNPR5,PALPH5,PXPP)*
!     WHERE KDLEN    = First dimension: Max number of observations, this set
!           KLEN     = Actual number of observations
!           KHORIZ   = Number of profiles per plane
!           KMXRAD   = Second dimension (radiance data)
!           KNRAD    = Actual number of radiances per observation
!           KOBSTYPE = Obs. type
!           YDLIMBGRP= Limb group table for this set
!           PICHAN   = Channel numbers
!           PITAN    = Tangent height/pressure numbers
!           POROG5   = Orography
!           PRESH    = Grad. with respect to half level pressures
!           PRESF    =          "            full level pressures
!           PXP      =          "            intemediate array
!           PXPD     =          "            .................
!           PUF      =          "            U at model full levels
!           PVF      =          "            V at model full levels
!           PTF      =          "            T at model full levels
!           PQF      =          "            Q at model full levels
!           PO3F     =          "            ozone at model full levels
!           PCLWF    =          "            cloud liquid water at full levels
!           PCIWF    =          "            cloud ice at model full levels 
!           PCCF     =          "            cloud cover at model full levels 
!           PTSTAR   =          "            T*
!           PT0      =          "            T0
!           PLNPR    =          "            Log of the ratio of pressure 
!           PALPH    =          "            coefficients of the hydrostatics 
!           PRESH5   = Trajectory for half level pressures
!           PRESF5   =          "     full level pressures
!           PXP5     =          "     intemediate array
!           PXPD5    =          "     .................
!           PUF5     =          "     U at model full levels
!           PVF5     =          "     V at model full levels
!           PTF5     =          "     T at model full levels
!           PQF5     =          "     Q at model full levels
!           PO3F5    =          "     ozone at model full levels
!           PCLWF5   =          "     cloud liquid water at model full levels
!           PCIWF5   =          "     cloud ice at model full levels 
!           PCCF5    =          "     cloud cover at model full levels 
!           PTSTAR5  =          "     T*
!           PT05     =          "     T0
!           PLNPR5   =          "     Log of the ratio of pressure 
!           PALPH5   =          "     coefficients of the hydrostatics 
!           PXPP     = Output values

!        RTL_HOP_2D_AD IS CALLED FROM HOPAD


!**   METHOD
!     ------

!**   EXTERNALS
!     ---------

!        PPOBSA/AD     - Interpolation in vertical
!        RTLIMB_HAT_AD - RTLIMB radiative transfer model

!**   MODIFICATIONS
!     -------------
     !  J. Hague: 21-Mar-2011 YDGOM Derived type added
!       A. Geer   28-May-2012 GOM rewrite
!       O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -------------------------------------------------------------------------

 USE PARKIND1 , ONLY : JPIM, JPRB
 USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
 USE YOMANCS  , ONLY : RDEGREES, RMDI
 USE YOMCST   , ONLY : RD
 USE YOMLUN   , ONLY : NULERR
 USE YOMLIMB  , ONLY : Y_LIMBGRP_T, NPNAV_RTL, NPMXTAN, NJPPF_RTL, LQTAN_PRES,&
  &                    PP_TOLERANCE, PP_MESO_DT_BY_DLNP, PP_MESO_P, DTHETA
 USE GOM_PLUS , ONLY : TYPE_GOM_PLUS
 USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW

 IMPLICIT NONE

 ! Subroutine arguments

 TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP5     ! Model variables at observation locations
 TYPE(IFS_DBASE_VIEW), INTENT(INOUT)  :: ROBHDR,SATHDR 
 INTEGER(KIND=JPIM),INTENT(IN)    :: KMXRAD! Maximum number of radiance obs. per profile
 INTEGER(KIND=JPIM),INTENT(IN)    :: KNRAD(YDGP5%NDLEN) ! Number of radiance obs.
 INTEGER(KIND=JPIM),INTENT(IN)    :: KOBSTYPE 
 TYPE(Y_LIMBGRP_T)   ,INTENT(IN)  :: YDLIMBGRP ! Info on limb group
!   PICHAN   : Channel index per radiance obs.
!   PITAN    : Tangent height index per radiance obs.
 REAL(KIND=JPRB),   INTENT(IN)    :: PICHAN(YDGP5%NDLEN,KMXRAD)
 REAL(KIND=JPRB),   INTENT(IN)    :: PITAN(YDGP5%NDLEN,KMXRAD)

 REAL(KIND=JPRB),   INTENT(INOUT) :: PXPP(YDGP5%NDLEN,KMXRAD)

 TYPE(TYPE_GOM_PLUS), INTENT(INOUT)  :: YDGP_AD ! model variables - AD

 ! Local variables

 ! LLRADCL_TAN:  Mask for radiances
 LOGICAL            :: LLRADCL_TAN(YDLIMBGRP%NMXCHAN*NJPPF_RTL,NPMXTAN)  

 INTEGER(KIND=JPIM) :: ICOUNTX(YDGP5%NDLEN)
 INTEGER(KIND=JPIM) :: ICHANNELS(YDLIMBGRP%NMXCHAN*NJPPF_RTL)
 INTEGER(KIND=JPIM) :: IPROFILES(YDLIMBGRP%NMXCHAN*NJPPF_RTL)
 INTEGER(KIND=JPIM) :: INTAN(NJPPF_RTL)
 INTEGER(KIND=JPIM) :: IERR(NJPPF_RTL)

 INTEGER(KIND=JPIM) :: ILSAT      ! Number of levels in RT model
 INTEGER(KIND=JPIM) :: JHORIZ     ! Number of profiles in horizontal 
 INTEGER(KIND=JPIM) :: IEND       
 INTEGER(KIND=JPIM) :: IDONE
 INTEGER(KIND=JPIM) :: JJPACK
 INTEGER(KIND=JPIM) :: IOBS
 INTEGER(KIND=JPIM) :: ILEVMESO   ! Level below PP_MESO_P or model top (whatever is higher)
 INTEGER(KIND=JPIM) :: ILEVTOP    ! Level below model top
 INTEGER(KIND=JPIM) :: IPACK
 INTEGER(KIND=JPIM) :: JF, JJF
 INTEGER(KIND=JPIM) :: IFIELD(3)
 INTEGER(KIND=JPIM) :: JLEV
 INTEGER(KIND=JPIM) :: JJPF
 INTEGER(KIND=JPIM) :: JCHAN
 INTEGER(KIND=JPIM) :: JRAD
 INTEGER(KIND=JPIM) :: JTAN
 INTEGER(KIND=JPIM) :: IDX_ZTAN_1  ! index of first element of ODB array column
 INTEGER(KIND=JPIM) :: IDX_PTAN_1  !  "
 INTEGER(KIND=JPIM) :: IDX_THTAN_1 !  "

 REAL(KIND=JPRB) :: ZPRES(YDGP5%NDLEN,YDLIMBGRP%NLSAT)         ! Fixed pres levels
 REAL(KIND=JPRB) :: ZTQOZPP(YDGP5%NDLEN,YDLIMBGRP%NLSAT,NPNAV_RTL,YDGP5%NHORIZ) ! Interpol. values
 REAL(KIND=JPRB) :: ZTQOZPP5(YDGP5%NDLEN,YDLIMBGRP%NLSAT,NPNAV_RTL,YDGP5%NHORIZ) ! Interpol. values
 REAL(KIND=JPRB) :: ZLNPRES(YDLIMBGRP%NLSAT)

 REAL(KIND=JPRB) :: ZMAXRT(YDLIMBGRP%NLSAT,NPNAV_RTL)   ! Limit profiles
 REAL(KIND=JPRB) :: ZMINRT(YDLIMBGRP%NLSAT,NPNAV_RTL)   ! for RTLIMB validity
 REAL(KIND=JPRB) :: ZPROF(YDLIMBGRP%NLSAT,NPNAV_RTL,YDGP5%NHORIZ,NJPPF_RTL) ! Profile values
 REAL(KIND=JPRB) :: ZPROF5(YDLIMBGRP%NLSAT,NPNAV_RTL,YDGP5%NHORIZ,NJPPF_RTL) ! Profile values
 REAL(KIND=JPRB) :: ZZTAN(NPMXTAN,NJPPF_RTL)           ! Tangent heights
 REAL(KIND=JPRB) :: ZPTAN(NPMXTAN,NJPPF_RTL)           ! Tangent pressures
 REAL(KIND=JPRB) :: ZTHTAN(NPMXTAN,NJPPF_RTL)          ! Tangent thetas
 REAL(KIND=JPRB) :: ZLAT(NJPPF_RTL)                    ! Latitude
 REAL(KIND=JPRB) :: ZRADCRV(NJPPF_RTL)                 ! Radius of curvature
 REAL(KIND=JPRB) :: ZX5

 ! ZRADCL_TAN: Limb radiances
 REAL(KIND=JPRB) :: ZRADCL_TAN(YDLIMBGRP%NMXCHAN*NJPPF_RTL,NPMXTAN) 
 REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ppnew.intfb.h"
#include "abor1.intfb.h"


!==============================================================

 IF (LHOOK) CALL DR_HOOK('RTL_HOP_2D_AD',0,ZHOOK_HANDLE)
 ZTQOZPP = 0.0_JPRB

 ! Get indices of first elements of required ODB array columns
 IDX_ZTAN_1  = SATHDR%GET_COLUMN_INDEX("ztan_1@limb")
 IDX_PTAN_1  = SATHDR%GET_COLUMN_INDEX("ptan_1@limb")
 IDX_THTAN_1 = SATHDR%GET_COLUMN_INDEX("thtan_1@limb")

!*    1)     Interpolate T, q, and O3 to fixed pressure levels (direct model)

 ILSAT = YDLIMBGRP%NLSAT
 ICOUNTX(1:YDGP5%NDLEN) = ILSAT

 DO JLEV = 1, ILSAT
   ZPRES(1:YDGP5%NDLEN,JLEV) = YDLIMBGRP%RADPRE(JLEV)
   ZLNPRES(JLEV)      = LOG(YDLIMBGRP%RADPRE(JLEV))
 ENDDO

 DO JHORIZ = 1, YDGP5%NHORIZ
   CALL PPNEW(YDGP5,ZPRES,ICOUNTX,ZTQOZPP5(:,:,:,JHORIZ),CDPAR='RTL',KHORIZ=JHORIZ)
 ENDDO 


!*    2)     Replace temperature extrapolated above model's top with
!*           values from fixed mesospheric temperature gradient; T=1 

 IOBS=1
 ILEVTOP=0
 DO JLEV = ILSAT, 1, -1
   IF ( YDLIMBGRP%RADPRE(JLEV) >= YDGP5%PRESF(IOBS,1,1) ) ILEVTOP = JLEV
 ENDDO

 ILEVMESO = ILEVTOP
 DO JLEV = ILEVTOP, 1, -1
   IF ( YDLIMBGRP%RADPRE(JLEV) >= PP_MESO_P ) ILEVMESO = JLEV 
 ENDDO

 DO IOBS = 1, YDGP5%NDLEN
   DO JHORIZ = 1, YDGP5%NHORIZ
     DO JLEV = ILEVMESO-1, 1, -1
       ZTQOZPP5(IOBS,JLEV,1,JHORIZ) = ZTQOZPP5(IOBS,ILEVMESO,1,JHORIZ)  &
        &   + (ZLNPRES(JLEV) - ZLNPRES(ILEVMESO)) * PP_MESO_DT_BY_DLNP
     ENDDO

     ! Dry geopotential
     DO JLEV = ILEVTOP-1, 1, -1
       ZTQOZPP5(IOBS,JLEV,3,JHORIZ) = ZTQOZPP5(IOBS,JLEV+1,3,JHORIZ)    &
        &   + 0.5_JPRB * (   ZTQOZPP5(IOBS,JLEV  ,1,JHORIZ)             &
        &                  + ZTQOZPP5(IOBS,JLEV+1,1,JHORIZ))            &
        &     * RD * ( ZLNPRES(JLEV+1) - ZLNPRES(JLEV) )
     ENDDO
   ENDDO
 ENDDO

!*    3)     Separate into suitable chunks of work (following RADTR)
!*           and call RTLIMB model

!*    3.1    Some preparations
!*    ------------------------------------------------------------------

 IPACK=(YDGP5%NDLEN-1)/NJPPF_RTL + 1     ! Number of packets

 ZMAXRT(:,1)=YDLIMBGRP%TMAXRT(:)
 ZMAXRT(:,2)=YDLIMBGRP%QMAXRT(:)
 ZMAXRT(:,4)=YDLIMBGRP%O3MAXRT(:)
 ZMINRT(:,1)=YDLIMBGRP%TMINRT(:)
 ZMINRT(:,2)=YDLIMBGRP%QMINRT(:)
 ZMINRT(:,4)=YDLIMBGRP%O3MINRT(:)

!        Profile and channel indeces (see 3.2.2)

 DO JJPF = 1, NJPPF_RTL
   DO JCHAN = 1, YDLIMBGRP%NMXCHAN
     IPROFILES((JJPF-1)*YDLIMBGRP%NMXCHAN + JCHAN) = JJPF
     ICHANNELS((JJPF-1)*YDLIMBGRP%NMXCHAN + JCHAN) = JCHAN
   ENDDO
 ENDDO

!*    3.2    Loop through packets
!*    ------------------------------------------------------------------

 IDONE=0
 PACKET_LOOP: DO JJPACK=1,IPACK
   IERR(:)=0

   IEND = MIN(NJPPF_RTL, YDGP5%NDLEN-IDONE)

!*    3.2.1  Check validity limits for regressions (direct)
!*           Temperature=1, Humidity=2, Z=3, Ozone=4 

   IFIELD = (/ 1, 2, 4 /)
   DO JJF=1,3
     JF = IFIELD(JJF)
     DO JHORIZ=1,YDGP5%NHORIZ
       DO JLEV=1,ILSAT
         DO JJPF=1,IEND
           ZX5 = ZTQOZPP5(JJPF+IDONE,JLEV,JF,JHORIZ)
           IF(ZX5 > (1.0_JPRB + PP_TOLERANCE) * ZMAXRT(JLEV,JF)) THEN
             ZPROF5(JLEV,JF,JHORIZ,JJPF) =                    &
              &     (1.0_JPRB + PP_TOLERANCE) * ZMAXRT(JLEV,JF)
           ELSEIF(ZX5 < (1.0_JPRB - PP_TOLERANCE) * ZMINRT(JLEV,JF)) THEN
             ZPROF5(JLEV,JF,JHORIZ,JJPF) =                    &
              &     (1.0_JPRB - PP_TOLERANCE) * ZMINRT(JLEV,JF)
           ELSE
             ZPROF5(JLEV,JF,JHORIZ,JJPF) = ZX5
           ENDIF
         ENDDO
       ENDDO
     ENDDO
   ENDDO
   DO JHORIZ=1,YDGP5%NHORIZ
     DO JLEV=1,ILSAT
       DO JJPF=1,IEND
         ZPROF5(JLEV,3,JHORIZ,JJPF) = ZTQOZPP5(JJPF+IDONE,JLEV,3,JHORIZ)
       ENDDO
     ENDDO
   ENDDO

!*    3.2.2  Set up which channels and tangent heights should be
!*           calculated.
!*           Channel numbers refer to channel numbers in RTLIMB
!*           coefficient file.
!*           Extract tangent height parameters.

   LLRADCL_TAN(:,:) = .FALSE.
   DO JJPF = 1, IEND

     INTAN(JJPF) = NINT(SATHDR%LIMB%NTAN(JJPF+IDONE))
     IF( INTAN(JJPF) > NPMXTAN )THEN
       WRITE(NULERR,*)'RTL_HOP_2D_AD: ntan too large:',INTAN(JJPF)
       CALL ABOR1('RTL_HOP_2D_AD: ntan too large')
     ENDIF
     DO JTAN = 1, INTAN(JJPF)
       ZZTAN(JTAN,JJPF)  = SATHDR%DATA(JJPF+IDONE, IDX_ZTAN_1+(JTAN-1))
       ZPTAN(JTAN,JJPF)  = SATHDR%DATA(JJPF+IDONE, IDX_PTAN_1+(JTAN-1))
       ZTHTAN(JTAN,JJPF) = SATHDR%DATA(JJPF+IDONE, IDX_THTAN_1+(JTAN-1))
     ENDDO

     DO JRAD = 1, KNRAD(JJPF+IDONE)
       JCHAN = NINT(PICHAN(JJPF+IDONE,JRAD))
       JTAN  = NINT(PITAN(JJPF+IDONE,JRAD))
       IF( .NOT. LQTAN_PRES                                                   &
        & .OR. (ZPTAN(JTAN,JJPF) > 0.0_JPRB .AND. ZPTAN(JTAN,JJPF) /= RMDI ) )&
        &  LLRADCL_TAN((JJPF-1)*YDLIMBGRP%NMXCHAN + JCHAN,JTAN) = .TRUE.  
     ENDDO

     ZLAT(JJPF)    = ROBHDR%HDR%LAT(JJPF+IDONE)*RDEGREES
     ZRADCRV(JJPF) = SATHDR%GNSSRO%RADCURV(JJPF+IDONE)

   ENDDO

!   Adjoint

!*    AD.3.2.4  Construct output array containing model radiances (adjoint)

   ZRADCL_TAN(:,:) = 0.0_JPRB 
   DO JJPF = 1, IEND
     DO JRAD = 1, KNRAD(JJPF+IDONE)
       JCHAN = NINT(PICHAN(JJPF+IDONE,JRAD))
       JTAN  = NINT(PITAN(JJPF+IDONE,JRAD))
       ZRADCL_TAN((JJPF-1)*YDLIMBGRP%NMXCHAN+JCHAN,JTAN)= PXPP(JJPF+IDONE,JRAD)
     ENDDO
   ENDDO

!*    AD.3.2.3  Call RTLIMB (adjoint)

   CALL RTLIMB_HAT_AD(ILSAT, IEND, YDGP5%NHORIZ, YDLIMBGRP%NMXCHAN, NPMXTAN,     &
    & DTHETA*RDEGREES, ICHANNELS, IPROFILES, INTAN, ZZTAN, ZPTAN, ZTHTAN,  &
    & ZLAT,ZRADCRV,YDLIMBGRP%RADPRE/100.0_JPRB,ZPROF,ZPROF5,               &
    & YDLIMBGRP%RTCOEF_POS,                                                &
    & LLRADCL_TAN(1:YDLIMBGRP%NMXCHAN*IEND,:),                             &
    & ZRADCL_TAN(1:YDLIMBGRP%NMXCHAN*IEND,:),IERR)

   IF(ANY(IERR /= 0))THEN
     WRITE(NULERR,*)'***RTLIMB_AD error***'
     CALL ABOR1('RTL_HOP_2D_AD: RTLIMB_AD error')
   ENDIF

!*    AD.3.2.1  Check validity limits for regressions (adjoint)
!*           Temperature=1, Humidity=2, Z=3, Ozone=4

   DO JJF=1,3
     JF = IFIELD(JJF)
     DO JHORIZ=1,YDGP5%NHORIZ
       DO JLEV=1,ILSAT
         DO JJPF=1,IEND
           ZX5 = ZTQOZPP5(JJPF+IDONE,JLEV,JF,JHORIZ)
           IF(      ZX5 <= (1.0_JPRB + PP_TOLERANCE) * ZMAXRT(JLEV,JF)   &
            & .AND. ZX5 >= (1.0_JPRB - PP_TOLERANCE) * ZMINRT(JLEV,JF)) THEN
             ZTQOZPP(JJPF+IDONE,JLEV,JF,JHORIZ) =            &
              & ZTQOZPP(JJPF+IDONE,JLEV,JF,JHORIZ) + ZPROF(JLEV,JF,JHORIZ,JJPF)
           ENDIF
         ENDDO
       ENDDO
     ENDDO
   ENDDO

   DO JHORIZ=1,YDGP5%NHORIZ
     DO JLEV=1,ILSAT
       DO JJPF=1,IEND
         ZTQOZPP(JJPF+IDONE,JLEV,3,JHORIZ) =                &
          & ZTQOZPP(JJPF+IDONE,JLEV,3,JHORIZ) + ZPROF(JLEV,3,JHORIZ,JJPF)
       ENDDO
     ENDDO
   ENDDO

   IDONE=IDONE+IEND 
 ENDDO PACKET_LOOP

!*    AD.2)  Replace temperature and geopotential extrapolated above model's 
!*           top with values from fixed mesospheric temperature gradient; T=1 

 DO IOBS = 1, YDGP5%NDLEN
   DO JHORIZ=1,YDGP5%NHORIZ
     ! Dry geopotential
     DO JLEV = 1, ILEVTOP-1
       ZTQOZPP(IOBS,JLEV+1,3,JHORIZ)  =                   &
        &   ZTQOZPP(IOBS,JLEV+1,3,JHORIZ) + ZTQOZPP(IOBS,JLEV,3,JHORIZ)
       ZTQOZPP(IOBS,JLEV  ,1,JHORIZ)  = ZTQOZPP(IOBS,JLEV  ,1,JHORIZ) &
        &   + 0.5_JPRB * RD * ( ZLNPRES(JLEV+1) - ZLNPRES(JLEV) )     &
        &                   * ZTQOZPP(IOBS,JLEV,3,JHORIZ)
       ZTQOZPP(IOBS,JLEV+1,1,JHORIZ)  = ZTQOZPP(IOBS,JLEV+1,1,JHORIZ) &
        &   + 0.5_JPRB * RD * ( ZLNPRES(JLEV+1) - ZLNPRES(JLEV) )     &
        &                   * ZTQOZPP(IOBS,JLEV,3,JHORIZ)
       ZTQOZPP(IOBS,JLEV,3,JHORIZ)  = 0.0_JPRB
     ENDDO

     DO JLEV = 1, ILEVMESO-1
       ZTQOZPP(IOBS,ILEVMESO,1,JHORIZ) =                   &
        &   ZTQOZPP(IOBS,ILEVMESO,1,JHORIZ) + ZTQOZPP(IOBS,JLEV,1,JHORIZ)
       ZTQOZPP(IOBS,JLEV,1,JHORIZ)    = 0.0_JPRB
     ENDDO
   ENDDO
 ENDDO


!*    AD.1)     Interpolate T, q, and O3 to fixed pressure levels (adjoint)

 DO JHORIZ = 1, YDGP5%NHORIZ
   CALL PPNEW(YDGP5,ZPRES,ICOUNTX,ZTQOZPP(:,:,:,JHORIZ),CDPAR='RTL',KHORIZ=JHORIZ,YDGP_AD=YDGP_AD)
 ENDDO

 IF (LHOOK) CALL DR_HOOK('RTL_HOP_2D_AD',1,ZHOOK_HANDLE)


END SUBROUTINE RTL_HOP_2D_AD
