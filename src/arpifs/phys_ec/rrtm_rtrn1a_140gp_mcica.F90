 SUBROUTINE RRTM_RTRN1A_140GP_MCICA &
 &( KLEV, KSTART, KEND, KCOLS ,&
 &  PCLDFRAC, PTAUCLD, PABSS1 ,&
 &  POD , PTAUSF1 ,&
 &  PTOTDFLUC,PTOTDFLUX,PTOTUFLUC,PTOTUFLUX,&
 &  PTAVEL,PZ,PTZ,PTBOUND,PFRAC,PSEMISS,PSEMISLW )  

!     Reformatted for F90 by JJMorcrette, ECMWF, 980714
!     Speed-up by D.Salmond, ECMWF, 9907
!     Bug-fix by M.J. Iacono, AER, Inc., 9911
!     Bug-fix by JJMorcrette, ECMWF, 991209 (RAT1, RAT2 initialization)
!     Speed-up by D. Salmond, ECMWF, 9912
!     Bug-fix by JJMorcrette, ECMWF, 0005 (extrapolation T<160K)
!     Speed-up by D. Salmond, ECMWF, 000515
!     McICA JJMorcrette       ECMWF, 20050110

!-* This program calculates the upward fluxes, downward fluxes,
!   and heating rates for an arbitrary atmosphere.  The input to
!   this program is the atmospheric profile and all Planck function
!   information.  First-order "numerical" quadrature is used for the 
!   angle integration, i.e. only one exponential is computed per layer
!   per g-value per band. 
!   Consistent with McICA, cloud fraction is only 0 or 1 and the routine has 
!   been cleaned of all calculations related to partial cloud cover.


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARRRTM  , ONLY : JPBAND   ,JPGPT   ,JPLAY
USE YOERRTAB , ONLY : BPADE
USE YOERRTWN , ONLY : TOTPLNK  ,DELWAVE
USE YOERRTFTR, ONLY : NGB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOLS

REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLDFRAC(KCOLS,JPLAY) ! Cloud fraction
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTAUCLD(JPLAY,KCOLS) ! Spectral optical thickness
REAL(KIND=JPRB)   ,INTENT(IN)    :: PABSS1(JPGPT*JPLAY) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POD(JPGPT,JPLAY) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTAUSF1(JPGPT*JPLAY) 

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTOTDFLUC(0:JPLAY) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTOTDFLUX(0:JPLAY) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTOTUFLUC(0:JPLAY) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTOTUFLUX(0:JPLAY) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTAVEL(JPLAY) 
REAL(KIND=JPRB)                  :: PZ(0:JPLAY) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTZ(0:JPLAY) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTBOUND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRAC(JPGPT,JPLAY) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSEMISS(JPBAND) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSEMISLW 
!- from PROFILE             
!- from SP             
!- from SURFACE             
INTEGER(KIND=JPIM) :: INDLAY(JPLAY),INDLEV(0:JPLAY)

REAL(KIND=JPRB) :: ZBBU1(JPGPT*JPLAY),ZBBUTOT1(JPGPT*JPLAY)
REAL(KIND=JPRB) :: ZTLAYFRAC(JPLAY),ZTLEVFRAC(0:JPLAY)
REAL(KIND=JPRB) :: ZBGLEV(JPGPT)
!-- DS_000515
REAL(KIND=JPRB) :: ZZPLVL(JPBAND+1,0:JPLAY),ZZPLAY(JPBAND+1,0:JPLAY),ZWTNUM(3)
REAL(KIND=JPRB) :: ZPLVL(JPGPT+1,0:JPLAY)  ,ZPLAY(JPGPT+1,JPLAY)
!-- DS_000515
REAL(KIND=JPRB) :: ZODCLDNW(JPGPT,JPLAY), ZEFCLFRNW(JPGPT,JPLAY)
REAL(KIND=JPRB) :: ZSEMIS(JPGPT),ZRADUEMIT(JPGPT)

REAL(KIND=JPRB) :: ZRADCLRU1(JPGPT) ,ZRADCLRD1(JPGPT)
REAL(KIND=JPRB) :: ZRADLU1(JPGPT)   ,ZRADLD1(JPGPT)

REAL(KIND=JPRB) :: ZABSCLDNW(JPGPT,JPLAY)
REAL(KIND=JPRB) :: ZATOT1(JPGPT*JPLAY)

REAL(KIND=JPRB) :: ZSURFEMIS(JPBAND),ZPLNKEMIT(JPBAND)

INTEGER(KIND=JPIM) :: istcld(jplay+1),istcldd(0:jplay)
!******

!REAL_B :: ZPLVL(JPGPT+1,JPLAY)  ,ZPLAY(JPGPT+1,JPLAY)
!REAL_B :: ZTRNCLD(JPGPT+1,JPLAY),ZTAUCLD(JPGPT+1,JPLAY)

INTEGER(KIND=JPIM) :: IBAND, IENT, INDBOUND, INDEX, IPR, JLAY, JLEV, INBI

REAL(KIND=JPRB) :: ZBBD, ZBBDTOT, ZBGLAY, ZDBDTLAY, ZDBDTLEV,&
 & ZDELBGDN, ZDELBGUP, ZDRAD1, ZDRADCL1, ZFACTOT1, &
 & ZGASSRC, ZODSM, ZPLANKBND, ZRADCLD, ZRADD, ZSUMPL, &
 & ZSUMPLEM, ZTBNDFRAC, ZURAD1, ZURADCL1, ZEXTAU  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------
! Input
!  JPLAY                 ! Maximum number of model layers
!  JPGPT                 ! Total number of g-point subintervals
!  JPBAND                ! Number of longwave spectral bands
!  SECANG                ! Diffusivity angle
!  WTNUM                 ! Weight for radiance to flux conversion
!  KLEV                  ! Number of model layers
!  PAVEL(JPLAY)          ! Mid-layer pressures (hPa)
!  PZ(0:JPLAY)           ! Interface pressures (hPa)
!  TAVEL(JPLAY)          ! Mid-layer temperatures (K)
!  TZ(0:JPLAY)           ! Interface temperatures (K)
!  TBOUND                ! Surface temperature
!  CLDFRAC(JPLAY)        ! Layer cloud fraction
!  TAUCLD(JPLAY,JPBAND)  ! Layer cloud optical thickness
!  ITR
!  PFRAC(JPGPT,JPLAY)    ! Planck function fractions
!  ICLDLYR(JPLAY)        ! Flag for cloudy layers
!  ICLD                  ! Flag for cloudy column
!  IREFLECT              ! Flag for specular reflection
!  SEMISS(JPBAND)        ! Surface spectral emissivity
!  BPADE                 ! Pade constant
!  OD                    ! Clear-sky optical thickness
!  TAUSF1                ! 
!  ABSS1                 !  

!  ABSS(JPGPT*JPLAY)     !
!  ABSCLD(JPLAY)         !
!  ATOT(JPGPT*JPLAY)     !
!  ODCLR(JPGPT,JPLAY)    ! 
!  ODCLD(JPBAND,JPLAY)   !
!  EFCLFR1(JPBAND,JPLAY) ! Effective cloud fraction
!  RADLU(JPGPT)          ! Upward radiance
!  URAD                  ! Spectrally summed upward radiance
!  RADCLRU(JPGPT)        ! Clear-sky upward radiance
!  CLRURAD               ! Spectrally summed clear-sky upward radiance
!  RADLD(JPGPT)          ! Downward radiance
!  DRAD                  ! Spectrally summed downward radiance
!  RADCLRD(JPGPT)        ! Clear-sky downward radiance
!  CLRDRAD               ! Spectrally summed clear-sky downward radiance

! Output
!  TOTUFLUX(0:JPLAY)     ! Upward longwave flux
!  TOTDFLUX(0:JPLAY)     ! Downward longwave flux
!  TOTUFLUC(0:JPLAY)     ! Clear-sky upward longwave flux
!  TOTDFLUC(0:JPLAY)     ! Clear-sky downward longwave flux

!--------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RRTM_RTRN1A_140GP_MCICA',0,ZHOOK_HANDLE)
ZWTNUM(1)=0.5_JPRB
ZWTNUM(2)=0.0_JPRB
ZWTNUM(3)=0.0_JPRB

!-start JJM_000511
IF (PTBOUND < 339._JPRB .AND. PTBOUND >= 160._JPRB ) THEN
  INDBOUND = PTBOUND - 159._JPRB
  ZTBNDFRAC = PTBOUND - INT(PTBOUND)
ELSEIF (PTBOUND >= 339._JPRB ) THEN
  INDBOUND = 180
  ZTBNDFRAC = PTBOUND - 339._JPRB
ELSEIF (PTBOUND < 160._JPRB ) THEN
  INDBOUND = 1
  ZTBNDFRAC = PTBOUND - 160._JPRB
ENDIF  
!-end JJM_000511
  
DO JLAY = 0, KLEV
  PTOTUFLUC(JLAY) = 0.0_JPRB
  PTOTDFLUC(JLAY) = 0.0_JPRB
  PTOTUFLUX(JLAY) = 0.0_JPRB
  PTOTDFLUX(JLAY) = 0.0_JPRB
!-start JJM_000511
  IF (PTZ(JLAY) < 339._JPRB .AND. PTZ(JLAY) >= 160._JPRB ) THEN
    INDLEV(JLAY) = PTZ(JLAY) - 159._JPRB
    ZTLEVFRAC(JLAY) = PTZ(JLAY) - INT(PTZ(JLAY))
  ELSEIF (PTZ(JLAY) >= 339._JPRB ) THEN
    INDLEV(JLAY) = 180
    ZTLEVFRAC(JLAY) = PTZ(JLAY) - 339._JPRB
  ELSEIF (PTZ(JLAY) < 160._JPRB ) THEN
    INDLEV(JLAY) = 1
    ZTLEVFRAC(JLAY) = PTZ(JLAY) - 160._JPRB
  ENDIF    
!-end JJM_000511
ENDDO
!print 9901,ZTLEVFRAC(0),ZTLEVFRAC(KLEV)
9901 format(1x,'rrtm: ',10E12.5)

ZSUMPL   = 0.0_JPRB
ZSUMPLEM = 0.0_JPRB

ISTCLD(1) = 1
ISTCLDD(KLEV) = 1

DO JLEV = 1, KLEV
!-- DS_000515
!-start JJM_000511
  IF (PTAVEL(JLEV) < 339._JPRB .AND. PTAVEL(JLEV) >= 160._JPRB ) THEN
    INDLAY(JLEV) = PTAVEL(JLEV) - 159._JPRB
    ZTLAYFRAC(JLEV) = PTAVEL(JLEV) - INT(PTAVEL(JLEV))
  ELSEIF (PTAVEL(JLEV) >= 339._JPRB ) THEN
    INDLAY(JLEV) = 180
    ZTLAYFRAC(JLEV) = PTAVEL(JLEV) - 339._JPRB
  ELSEIF (PTAVEL(JLEV) < 160._JPRB ) THEN
    INDLAY(JLEV) = 1
    ZTLAYFRAC(JLEV) = PTAVEL(JLEV) - 160._JPRB
  ENDIF  
!-end JJM_000511
ENDDO
!-- DS_000515


!- Loop over frequency bands.

DO IBAND = KSTART, KEND
  ZDBDTLEV = TOTPLNK(INDBOUND+1,IBAND)-TOTPLNK(INDBOUND,IBAND)
  ZPLANKBND = DELWAVE(IBAND) * (TOTPLNK(INDBOUND,IBAND) + ZTBNDFRAC * ZDBDTLEV)
  ZDBDTLEV = TOTPLNK(INDLEV(0)+1,IBAND) -TOTPLNK(INDLEV(0),IBAND)
!-- DS_000515
  ZZPLVL(IBAND,0) = DELWAVE(IBAND)&
   & * (TOTPLNK(INDLEV(0),IBAND) + ZTLEVFRAC(0)*ZDBDTLEV)  

  ZSURFEMIS(IBAND) = PSEMISS(IBAND)
  ZPLNKEMIT(IBAND) = ZSURFEMIS(IBAND) * ZPLANKBND
  ZSUMPLEM  = ZSUMPLEM + ZPLNKEMIT(IBAND)
  ZSUMPL    = ZSUMPL   + ZPLANKBND
!--DS
!  print 9880,IBAND,ZZPLVL(IBAND,0)
9880 format(1x,'ZZPLVL(',I3,')=',E13.6)
ENDDO
!---

!-- DS_000515
DO JLEV = 1, KLEV
  DO IBAND = KSTART, KEND
!----              
!- Calculate the integrated Planck functions for at the
!  level and layer temperatures.
!  Compute cloud transmittance for cloudy layers.
    ZDBDTLEV = TOTPLNK(INDLEV(JLEV)+1,IBAND) - TOTPLNK(INDLEV(JLEV),IBAND)
    ZDBDTLAY = TOTPLNK(INDLAY(JLEV)+1,IBAND) - TOTPLNK(INDLAY(JLEV),IBAND)
!-- DS_000515
    ZZPLAY(IBAND,JLEV) = DELWAVE(IBAND)&
     & *(TOTPLNK(INDLAY(JLEV),IBAND)+ZTLAYFRAC(JLEV)*ZDBDTLAY)  
    ZZPLVL(IBAND,JLEV) = DELWAVE(IBAND)&
     & *(TOTPLNK(INDLEV(JLEV),IBAND)+ZTLEVFRAC(JLEV)*ZDBDTLEV)  
!-- DS_000515
  ENDDO
ENDDO

PSEMISLW = ZSUMPLEM / ZSUMPL

DO IPR = 1, JPGPT
  INBI = NGB(IPR)
  DO JLEV =  1 , KLEV
    ZPLAY(IPR,JLEV) = ZZPLAY(INBI,JLEV)
!!!    ZPLVL(IPR,JLEV) = ZZPLVL(INBI,JLEV-1)
    ZPLVL(IPR,JLEV) = ZZPLVL(INBI,JLEV)
    ZPLVL(IPR, 0  ) = ZZPLVL(INBI, 0  )
  ENDDO
ENDDO
!----      

!- For cloudy layers, set cloud parameters for radiative transfer.
DO JLEV = 1, KLEV
  DO IPR = 1, JPGPT
    ZEXTAU = MIN( PTAUCLD(JLEV,IPR), 200._JPRB )          
    ZODCLDNW(IPR,JLEV) = PTAUCLD(JLEV,IPR)
    ZABSCLDNW(IPR,JLEV) = 1.0_JPRB - EXP( -ZEXTAU)    
    ZEFCLFRNW(IPR,JLEV) = ZABSCLDNW(IPR,JLEV) * PCLDFRAC(IPR,JLEV)
  ENDDO
ENDDO

!- Initialize for radiative transfer.
DO IPR = 1, JPGPT
  ZRADCLRD1(IPR) = 0.0_JPRB
  ZRADLD1(IPR)   = 0.0_JPRB
  INBI = NGB(IPR)
  ZSEMIS(IPR) = ZSURFEMIS(INBI)
  ZRADUEMIT(IPR) = PFRAC(IPR,1) * ZPLNKEMIT(INBI)
!!!  ZBGLEV(IPR) = PFRAC(IPR,KLEV) * ZPLVL(INBI,KLEV)
!!!  ZBGLEV(IPR) = PFRAC(IPR,KLEV) * ZZPLVL(INBI,KLEV)
  ZBGLEV(IPR) = PFRAC(IPR,KLEV) * ZPLVL(IPR,KLEV)

!  print 9890,IPR,ZBGLEV(IPR),PFRAC(IPR,KLEV),ZPLVL(IPR,KLEV)
9890 format(1x,'BGLEV',I4,3E14.7)
ENDDO

!- Downward radiative transfer.
!  *** DRAD1 holds summed radiance for total sky stream
!  *** DRADCL1 holds summed radiance for clear sky stream

DO JLEV = KLEV, 1, -1
  ZDRAD1   = 0.0_JPRB
  ZDRADCL1 = 0.0_JPRB

!  *** for a layer, either fully clear or overcast
  IENT = JPGPT * (JLEV-1)
  DO IPR = 1, JPGPT
    INDEX = IENT + IPR
    ZBGLAY = PFRAC(IPR,JLEV) * ZPLAY(IPR,JLEV)
    ZDELBGUP     = ZBGLEV(IPR) - ZBGLAY
    ZBBU1(INDEX) = ZBGLAY + PTAUSF1(INDEX) * ZDELBGUP
    ZBGLEV(IPR) = PFRAC(IPR,JLEV) * ZPLVL(IPR,JLEV-1)
    ZDELBGDN = ZBGLEV(IPR) - ZBGLAY
    ZBBD = ZBGLAY + PTAUSF1(INDEX) * ZDELBGDN

!  Clear-sky downward radiance          
    ZRADCLRD1(IPR) = ZRADCLRD1(IPR)+(ZBBD-ZRADCLRD1(IPR))*PABSS1(INDEX)
    ZDRADCL1 = ZDRADCL1 + ZRADCLRD1(IPR)

!- total-sky downward flux          
    ZODSM = POD(IPR,JLEV) + ZODCLDNW(IPR,JLEV)
    ZFACTOT1 = ZODSM / (BPADE + ZODSM)
    ZBBUTOT1(INDEX) = ZBGLAY + ZFACTOT1 * ZDELBGUP
    ZATOT1(INDEX) = PABSS1(INDEX) + ZABSCLDNW(IPR,JLEV)&
      &           - PABSS1(INDEX) * ZABSCLDNW(IPR,JLEV)  
    ZBBDTOT = ZBGLAY + ZFACTOT1 * ZDELBGDN
    ZGASSRC = ZBBD * PABSS1(INDEX)

    ZRADLD1(IPR) = ZRADLD1(IPR) &
      &          - ZRADLD1(IPR)*(PABSS1(INDEX)+ZEFCLFRNW(IPR,JLEV) &
      &          * (1._JPRB - PABSS1(INDEX))) &
      &          + ZGASSRC &
      &          + PCLDFRAC(IPR,JLEV)*(ZBBDTOT*ZATOT1(INDEX) - ZGASSRC)
    ZDRAD1 = ZDRAD1 + ZRADLD1(IPR)

!    if (IPR == 1 .AND. Jlev <= 2) then
!      print 9891,jlev,IPR, ZBGLAY,ZDELBGUP,ZBBU1(INDEX),ZBGLEV(IPR),PFRAC(IPR,JLEV),ZPLVL(IPR,JLEV-1),ZDELBGDN,ZBBD,PABSS1(INDEX),PTAUSF1(INDEX),ZRADCLRD1(IPR)
9891  format(1x,2I4,11E12.5)
!    endif

  ENDDO

!  print 9902,JLEV,ZDRADCL1
9902 format(1x,'ZDRADCL1=',I3,E13.6)

  PTOTDFLUC(JLEV-1) = ZDRADCL1 * ZWTNUM(1)
  PTOTDFLUX(JLEV-1) = ZDRAD1   * ZWTNUM(1)
ENDDO


! Spectral reflectivity and reflectance
! Includes the contribution of spectrally varying longwave emissivity 
! and reflection from the surface to the upward radiative transfer.
! Note: Spectral and Lambertian reflections are identical for the one
! angle flux integration used here.

ZURAD1   = 0.0_JPRB
ZURADCL1 = 0.0_JPRB

!IF (IREFLECT  ==  0) THEN
!- NB: Only Lambertian reflection is considered
DO IPR = 1, JPGPT
! Clear-sky radiance
  ZRADCLD = ZRADCLRD1(IPR)
  ZRADCLRU1(IPR) = ZRADUEMIT(IPR) + (1.0_JPRB - ZSEMIS(IPR)) * ZRADCLD
  ZURADCL1 = ZURADCL1 + ZRADCLRU1(IPR)

! Total sky radiance
  ZRADD = ZRADLD1(IPR)
  ZRADLU1(IPR) = ZRADUEMIT(IPR) + (1.0_JPRB - ZSEMIS(IPR)) * ZRADD
  ZURAD1 = ZURAD1 + ZRADLU1(IPR)
ENDDO
PTOTUFLUC(0) = ZURADCL1 * 0.5_JPRB
PTOTUFLUX(0) = ZURAD1 * 0.5_JPRB



!- Upward radiative transfer.
!- *** URAD1 holds the summed radiance for total sky stream
!- *** URADCL1 holds the summed radiance for clear sky stream
DO JLEV = 1, KLEV
  ZURAD1   = 0.0_JPRB
  ZURADCL1 = 0.0_JPRB

!  *** for a layer, either fully clear or overcast
  IENT = JPGPT * (JLEV-1)
  DO IPR = 1, JPGPT
    INDEX = IENT + IPR

!- clear-sky upward flux
    ZRADCLRU1(IPR) = ZRADCLRU1(IPR) + (ZBBU1(INDEX)-ZRADCLRU1(IPR))&
      & *PABSS1(INDEX)  
    ZURADCL1 = ZURADCL1 + ZRADCLRU1(IPR)

!- total-sky upward flux          
    ZGASSRC = ZBBU1(INDEX) * PABSS1(INDEX)
    ZRADLU1(IPR) = ZRADLU1(IPR) &
      &          - ZRADLU1(IPR)*(PABSS1(INDEX)+ZEFCLFRNW(IPR,JLEV) &
      &          * (1._JPRB - PABSS1(INDEX))) &
      &          + ZGASSRC &
      &          + PCLDFRAC(IPR,JLEV)*(ZBBUTOT1(INDEX)*ZATOT1(INDEX) - ZGASSRC)
    ZURAD1 = ZURAD1 + ZRADLU1(IPR)
  ENDDO

  PTOTUFLUC(JLEV) = ZURADCL1 * ZWTNUM(1)
  PTOTUFLUX(JLEV) = ZURAD1   * ZWTNUM(1)

ENDDO

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RRTM_RTRN1A_140GP_MCICA',1,ZHOOK_HANDLE)
END SUBROUTINE RRTM_RTRN1A_140GP_MCICA
