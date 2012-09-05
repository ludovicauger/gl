SUBROUTINE TM5_FPARAM(PO3COL,PO3TCOL,PCC_COL,PTAUI,PTAUS,PPRES,PSURF,PALB_IN,PSOL,&
 &                    PFACT)

!**** *TM5_FPARAM* - Approximates the actinic flux for a number of wavelengths

!     Purpose.
!     --------
!     Approximates the actinic flux for a number of wavelengths
!     Result is passed in "PFACT(1:7)

!**   Interface.
!     ----------
!     TM5_FPARAM is called from tm5_photolysis_rates
!
!        Explicit arguments :
!        --------------------
!        PO3COL  : HALF LEVEL O3 partial column       (INPUT)
!        PO3TCOL : Ozone total column in mol/cm2      (INPUT)
!        PCC_COL : overhead cloud cover               (INPUT)
!        PTAUI    : cloud optical thickness per level (INPUT)
!        PTAUS    : total cloud optical thickness     (INPUT)
!        PPRES   : pressure at full levels            (INPUT)
!        PSURF   : surface pressure                   (INPUT)
!        PALB    : surface albedo                     (INPUT)
!        PSOL    : solar zenith angle                 (INPUT)
!        PFACT    : approximated actinic flux         (OUTPUT)

!        Implicit arguments :    None.
!        --------------------

!     Externals.   None.
!     ----------

!     Author.
!     -------
!        Vincent Huijnen, based on IFS-routine GRG_FPARAM dedicated to NO2 by
!        Antje Dethof based on TM5 routine provided by Michiel van Weele

!     Modifications.
!     --------------
!        Original : 21-May-2007 (routine GRG_FPARAM.F90)
!        Original : 21-Sep-2009 (this routine)

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RPI
USE TM5_PHOTOLYSIS_MIX , ONLY :FINT

IMPLICIT NONE

REAL(KIND=JPRB),INTENT(IN)                  :: PO3COL,PO3TCOL
REAL(KIND=JPRB),INTENT(IN)                  :: PCC_COL,PTAUI,PTAUS
REAL(KIND=JPRB),INTENT(IN)                  :: PPRES,PSURF,PALB_IN,PSOL
REAL(KIND=JPRB),INTENT(OUT),DIMENSION(1:7)  :: PFACT

REAL(KIND=JPRB) :: ZTU,ZTUC,ZTL,ZTL2,ZTLC  !optical thicknesses lower/upper
REAL(KIND=JPRB) :: ZETU,ZETUC,ZETL,ZETLC  !exp(tau/mu)
REAL(KIND=JPRB) :: ZETO3               !for ozon or tau
REAL(KIND=JPRB) :: ZALA0,ZALAD
REAL(KIND=JPRB) :: ZALA0C,ZALADC,ZAL0,ZALD,ZAL0C,ZALDC
REAL(KIND=JPRB) :: ZETO3U
REAL(KIND=JPRB) :: ZAU,ZAU0,ZAU0C,ZAUC
REAL(KIND=JPRB) :: ZF0,ZF0C,ZFS,ZFSC
REAL(KIND=JPRB) :: ZFU,ZFUC,ZFD,ZFDC
REAL(KIND=JPRB) :: ZCREF, ZVO2
REAL(KIND=JPRB),PARAMETER      :: one_g = 1._JPRB-0.87_JPRB
REAL(KIND=JPRB),PARAMETER      :: one_g2 = 1._JPRB-0.87_JPRB*0.87_JPRB
INTEGER(KIND=JPIM)  :: IRD=2

INTEGER(KIND=JPIM),DIMENSION(5),PARAMETER  ::IBAND = (/ 3,4,5,6,7 /)
REAL(KIND=JPRB),DIMENSION(3:7),PARAMETER   ::ZTAUR = &
 &    (/ 1.177e-5, 1.067e-5, 0.919e-5, &
 &       0.498e-5, 0.0782e-5 /)
REAL(KIND=JPRB),DIMENSION(1:7),PARAMETER   :: ZCRS_O3 = &
 &     (/ 3.6448e-19, 1.7115e-18, 2.8218e-19, 1.1091e-19, &
 &        2.8145e-20, 1.9000e-23, 4.5500e-21/)
! crs_o2: cross-section o2 205 nm
REAL(KIND=JPRB),PARAMETER                  :: PCRS_O2 = 7.63e-24

! sp      from pa ---> #o2/cm2   
REAL(KIND=JPRB),PARAMETER     :: sp   = 6.022e23*1.e-4*0.2095/(28.964*1e-3*9.81)

INTEGER(KIND=JPIM) :: J,ip,ith ,IK
REAL(KIND=JPRB)    :: ZMU0,pp,ZDP,ZDTH,ZTTH,ZALB
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TM5_FPARAM',0,ZHOOK_HANDLE)

ZMU0 = cos(PSOL*RPI/180.)
ZALB = PALB_IN
ZALB=MAX(0.0_JPRB,MIN(ZALB,0.95_JPRB))
! limit albedo to maximum of 0.7 (over snow and ice). This corresponds better to TM5. 
! not sure whether it's best.
!ZALB = MIN(ZALB,0.7_JPRB)
!IF(ZALB < 0.7) THEN 
!  ZALB = 0.05 ! use low albedo for UV-VIS range, for regions that are not covered with snow.
!ENDIF

pp = MAX(102._JPRB-1.e-3_JPRB*PPRES,0.0_JPRB)
ip = int(pp)
ZDP = pp-ip
ZTTH = MIN(PSOL,89.9999_JPRB)*0.2_JPRB
ith = int(ZTTH)
ZDTH = ZTTH-ith

IF (PPRES < 2.0e4_JPRB) THEN

   !*         1a. Band 1:
   !             actinic flux only depends on ozone absorption and oxygen absorption

   j = 1_JPIM   

   ZCREF =( (1._JPRB-ZDP)*((1-ZDTH)*fint(ip  ,ith       ,j)      &
          &                 + ZDTH *fint(ip  ,ith+1_JPIM,j))     &
          & +  ZDP *((1._JPRB-ZDTH)*fint(ip+1_JPIM,ith  ,j)      &
          &                 + ZDTH *fint(ip+1_JPIM,ith+1_JPIM,j)) )
   !ozone and oxygen
   ZVO2  = PPRES*sp
   ZETO3 = exp(-(PCRS_O2*ZVO2 + ZCRS_O3(J)*PO3COL)/ZMU0)

   PFACT(J) =  ZCREF*ZETO3


   !*       1b.   Band 2:
   !             actinic flux only depends on ozone absorption

   J=2_JPIM


   ZCREF =( (1._JPRB-ZDP)*((1._JPRB-ZDTH)*fint(ip       ,ith       ,j)      &
          &                       + ZDTH *fint(ip       ,ith+1_JPIM,j))     &
          &       +  ZDP *((1._JPRB-ZDTH)*fint(ip+1_JPIM,ith       ,j)      &
          &                       + ZDTH *fint(ip+1_JPIM,ith+1_JPIM,j)) )

   ZETO3 = exp(-ZCRS_O3(J)*PO3COL/ZMU0)
   PFACT(J) =  ZCREF*ZETO3
ELSE
   PFACT(1)=0.0_JPRB
   PFACT(2)=0.0_JPRB
ENDIF

!*       2.   Other Bands

DO IK=1,5   ! over wavelength intervals
   J = IBAND(IK)

   ZTU    = ZTAUR(J)*PPRES        !optical thickness upper atmosphere clear
   ZTUC   = ZTU + one_g*PTAUI
   ZTL    = ZTAUR(J)*(PSURF - PPRES) !lower atmosphere
   ZTL2   = MAX(0._JPRB,PTAUS-PTAUI)  !mvw  prevent negatives
   ZTLC   = ZTL + one_g*ZTL2     !clouds included
   ZETU   = exp(-ZTU/ZMU0)
   ZETUC  = ZETU*exp(-PTAUI*one_g2/ZMU0)     !includes cloud effects
   ZETL   = exp(-ZTL/ZMU0)
   ZETLC  = ZETL*exp(-ZTL2*one_g2/ZMU0)      !includes cloud effects
   ZALA0  = 1._JPRB-(2._JPRB+3._JPRB*ZMU0+(2._JPRB-3._JPRB*ZMU0)*ZETL)/(4._JPRB+3._JPRB*ZTL)
   ZALAD  = 1._JPRB-4._JPRB/(4._JPRB+3._JPRB*ZTL)
   ZALA0C = 1._JPRB-(2._JPRB+3._JPRB*ZMU0+(2._JPRB-3._JPRB*ZMU0)*ZETLC)/(4._JPRB+3._JPRB*ZTLC)
   ZALADC = 1._JPRB-4._JPRB/(4._JPRB+3._JPRB*ZTLC)
   ZAL0   = ZALA0   + (1._JPRB-ZALA0) * ZALB * (1._JPRB-ZALAD)  / (1._JPRB-ZALB*ZALAD)
   ZALD   = ZALAD   + (1._JPRB-ZALAD) * ZALB * (1._JPRB-ZALAD)  / (1._JPRB-ZALB*ZALAD)
   ZAL0C  = ZALA0C  + (1._JPRB-ZALA0C)* ZALB * (1._JPRB-ZALADC) / (1._JPRB-ZALB*ZALADC)
   ZALDC  = ZALADC  + (1._JPRB-ZALADC)* ZALB * (1._JPRB-ZALADC) / (1._JPRB-ZALB*ZALADC)
   ZAU    = 1._JPRB-4._JPRB/(4._JPRB+3._JPRB*ZTU)
   ZAU0   = 1._JPRB-(2._JPRB+3._JPRB*ZMU0+(2._JPRB-3._JPRB*ZMU0)*ZETU) /(4._JPRB+3._JPRB*ZTU)
   ZAU0C  = 1._JPRB-(2._JPRB+3._JPRB*ZMU0+(2._JPRB-3._JPRB*ZMU0)*ZETUC)/(4._JPRB+3._JPRB*ZTUC)
   ZAUC   = 1._JPRB-4._JPRB/(4._JPRB+3._JPRB*ZTUC)

   IF (j /= 6_JPIM) THEN 
! actinic flux does depend on ozone absorption
     ZETO3  = exp(-ZCRS_O3(J)*PO3COL/ZMU0)
     ZETO3U = exp(-ZCRS_O3(J)*(PO3TCOL-PO3COL)*2.5_JPRB)
! Direct radiation
     ZF0    = ZETO3*ZETU
     ZF0C   = ZETO3*ZETUC
! Downward diffuse, only from events above p(i)
     ZFS    = IRD *ZMU0*(1._JPRB-ZAU0-ZETU)  *ZETO3
     ZFSC   = IRD *ZMU0*(1._JPRB-ZAU0C-ZETUC)*ZETO3
!correct lower albedo for ozone absorbtion
     ZAL0   = ZAL0     *ZETO3U      
     ZALD   = ZALD     *ZETO3U
     ZAL0C  = ZAL0C    *ZETO3U
     ZALDC  = ZALDC    *ZETO3U

   ELSEIF (J==6_JPIM) THEN
! actinic flux does not depend on ozone absorption
! Direct radiation
     ZF0    = ZETU   
     ZF0C   = ZETUC  
! Downward diffuse, only from events above p(i)
     ZFS    = IRD *ZMU0*(1._JPRB-ZAU0-ZETU)  
     ZFSC   = IRD *ZMU0*(1._JPRB-ZAU0C-ZETUC)

   ENDIF

! Upward diffuse radiation 

   ZFU   = (IRD *ZMU0*ZF0 *ZAL0  + ZALD *ZFS ) / (1._JPRB-ZALD *ZAU)
   ZFUC  = (IRD *ZMU0*ZF0C*ZAL0C + ZALDC*ZFSC) / (1._JPRB-ZALDC*ZAUC)

! Downward direct + diffuse radiation

   ZFD   = ZF0     + ZFS     + ZAU  *ZFU
   ZFDC  = ZF0C    + ZFSC    + ZAUC *ZFUC

!  Interpolate actinic flux Table

!   pp = MAX(102._JPRB-1.e-3_JPRB*PPRES,0.0_JPRB)
!   ip = int(pp)
!   ZDP = pp-ip
!   ZTTH = MIN(PSOL,89.9999_JPRB)*0.2_JPRB
!   ith = int(ZTTH)
!   ZDTH = ZTTH-ith
   ZCREF =( (1_JPRB-ZDP)*((1_JPRB-ZDTH)*fint(ip       ,ith       ,j)      &
            &                   + ZDTH *fint(ip       ,ith+1_JPIM,j))     &
            &    +  ZDP *((1_JPRB-ZDTH)*fint(ip+1_JPIM,ith       ,j)      &
            &                   + ZDTH *fint(ip+1_JPIM,ith+1_JPIM,j)) )

! Calculate actinic flux, weighted with the cloud fraction
! 
  PFACT(J) = (          PCC_COL  * (ZFDC + ZFUC) + &
            &  (1._JPRB-PCC_COL) * (ZFU + ZFD) ) * ZCREF
!   
ENDDO

IF (LHOOK) CALL DR_HOOK('TM5_FPARAM',1,ZHOOK_HANDLE)
END SUBROUTINE TM5_FPARAM



