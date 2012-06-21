SUBROUTINE AER_BDGTMSS &
 & ( KIDIA  , KFDIA   , KLON   , KLEV, KAERO, KWHAT, KWAVL, KSTART, KSTEP, &
 &   PAPH   , PAEROP  , PCAERO , PDZ , PRHCL, PCFLX, &
 &   PAERMSS, PAERMSST, PAERTAU, PAERTAUT, PAERTAUI &
 & )

!*** * AER_BDGTMSS* - COMPUTATION OF AEROSOL MASS(ES) AND OPTICAL DEPTH(S)

!**   INTERFACE.
!     ----------
!          *AER_BDGTMSS* IS CALLED FROM *CALLPAR*.

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2005-03-30
!     A. Benedetti: 2005-04-27 to compute aerosol optical mass from 
!                              optical depth
!     JJMorcrette : 20060721  16 wavelengths

!     PURPOSE.
!     --------
!     Depending on the value of KWHAT, either process:
!     - optical thickness from mass mixing ratio (KWHAT =0)
!     - mass mixing ratio from optical thickness (KWHAT/=0)
!
!     End products are:
!     - a total optical depth for each aerosol type separately        (PAERTAUT) 
!       and a total aerosol optical depth                             (PAERTAUI)
!     - a vertically integrated mass of aerosol for each aerosol type (PAERMSST)
!     
!     Depending on the value of KWAVL, the optical depths are produced
!     for different wavelengths (in nm)
!         KWVAL=  340,  380,  400,  440,  469,  500,  532,  555, 
!                 645,  670,  800,  858,  865, 1240, 1640, 2130

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST    ,ONLY : RG
USE YOEAEROP  ,ONLY : ALF_SU, ALF_OM, ALF_DD, ALF_SS, ALF_BC 
USE YOEAERSNK ,ONLY : RRHTAB
USE YOEAERSRC ,ONLY : NMAXTAER, NTYPAER 
USE YOMLUN    ,ONLY : NULOUT
USE YOEDBUG   ,ONLY : KSTPDBG, NSTPDBG

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

INTEGER(KIND=JPIM),INTENT(IN)  :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)  :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)  :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)  :: KAERO
INTEGER(KIND=JPIM),INTENT(IN)  :: KWAVL, KWHAT, KSTART, KSTEP

REAL(KIND=JPRB)   ,INTENT(IN)  :: PAPH(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PAEROP(KLON,KLEV,KAERO), PCAERO(KLON,KLEV,KAERO)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PDZ(KLON,KLEV)         , PRHCL(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PCFLX(KLON,KAERO)

REAL(KIND=JPRB)   ,INTENT(OUT) :: PAERMSS(KLON,KLEV,KAERO), PAERTAU(KLON,KLEV,KAERO)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PAERMSST(KLON,KAERO)    , PAERTAUT(KLON,KAERO), PAERTAUI(KLON)


!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM) :: IAER, IBIN, ICAER, ITAER, ITYP
INTEGER(KIND=JPIM) :: JAER, JK, JL, JTAB
INTEGER(KIND=JPIM) :: INAER(15), IRH(KLON,KLEV)
LOGICAL :: LLPRINT

!REAL(KIND=JPRB) :: ZALF(KAERO), ZAERDP, ZAERDZ, ZDP
REAL(KIND=JPRB) :: ZALF(KAERO), ZAERDP(KLON), ZAERMSS, ZDP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_BDGTMSS',0,ZHOOK_HANDLE)

LLPRINT=.FALSE.
DO JL=1,NSTPDBG
  IF (KSTEP == KSTPDBG(JL)) THEN
    LLPRINT=.TRUE.
  ENDIF
ENDDO

!-- units:
!   ------
! ZALF is the extinction coefficient           m2 g-1
! PAEROP is the aerosol mass mixing ratio      kg kg-1 
! PCAERO is the aerosol density                kg cm-3 (KWHAT=0)
! PCAERO is the optical thickness              ND     (KWHAT=2)

ICAER=0
DO JAER=1,NMAXTAER
  IF (NTYPAER(JAER) /= 0) THEN
    ITAER=NTYPAER(JAER)
    DO IAER=1,ITAER
      ICAER=ICAER+1
      INAER(ICAER)=JAER*10+IAER
    ENDDO
  ENDIF
ENDDO

IRH(:,:)=1
PAERTAUI(KIDIA:KFDIA)=0._JPRB
PAERMSS(:,:,:)= 0.0_JPRB

IF (KWHAT == 0) THEN 
!-- inputs PCAERO is aerosol density in kg cm-3 

!-- define RH index from "clear-sky" (not yet!) relative humidity
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      DO JTAB=1,12
        IF (PRHCL(JL,JK)*100._JPRB > RRHTAB(JTAB)) THEN
          IRH(JL,JK)=JTAB
        ENDIF
      ENDDO
    ENDDO
  ENDDO

  DO JAER=1,KAERO
    PAERMSST(KIDIA:KFDIA,JAER)=0._JPRB
    PAERTAUT(KIDIA:KFDIA,JAER)=0._JPRB
    ITYP=INAER(JAER)/10
    IBIN=INAER(JAER)-ITYP*10

!-- ITYP is the aerosol type 1:SS,   2:DD,   3:OM    4:BC,   5:SU,   6:FA,   7:BS,   8=VS,
!   IBIN is the bin index: 1-3:SS, 1-3:DD,   2:OM,   2:BC,   1:SU,   1:FA,   1:SB    1=VS,
!   N.B.: extinction coefficients are in m2 g-1

    DO JL=KIDIA,KFDIA
      ZAERDP(JL)=0._JPRB
    ENDDO

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        IF (ITYP == 1) THEN
          ZALF(JAER)=ALF_SS(IRH(JL,JK),KWAVL,IBIN)
        ELSEIF (ITYP == 2) THEN
          ZALF(JAER)=ALF_DD(IBIN,KWAVL)
        ELSEIF (ITYP == 3) THEN
          ZALF(JAER)=ALF_OM(IRH(JL,JK),KWAVL)
        ELSEIF (ITYP == 4 .OR. ITYP == 6) THEN
          ZALF(JAER)=ALF_BC(KWAVL)
        ELSEIF (ITYP == 5 .OR. ITYP == 7 .OR. ITYP == 8 .OR. ITYP == 9) THEN
          ZALF(JAER)=ALF_SU(IRH(JL,JK),KWAVL)
        ENDIF
!        ZAERDZ=PCAERO(JL,JK,JAER)*PDZ(JL,JK)*100._JPRB                           ! in kg cm-2
!        PAERMSS(JL,JK,JAER)=ZAERDZ * 1.E+04_JPRB                                 ! in kg m-2 

        ZAERMSS = PAEROP(JL,JK,JAER)*(PAPH(JL,JK)-PAPH(JL,JK-1))/RG 
        ZAERDP(JL)=ZAERDP(JL) + ZAERMSS
        PAERMSS(JL,JK,JAER) = ZAERMSS

!-PAERMSST in kg m-2, PAERTAU (ND = g m-2 * m2 g-1), PAERTAUT (ND)
        PAERMSST(JL,JAER)  =PAERMSST(JL,JAER)+PAERMSS(JL,JK,JAER)
! 	 PAERTAU(JL,JK,JAER)=ZAERDZ * 1.E-01_JPRB * ZALF(JAER)

        PAERTAU(JL,JK,JAER)=ZAERMSS * 1.E+03_JPRB * ZALF(JAER)
        PAERTAUT(JL,JAER)  =PAERTAUT(JL,JAER)+PAERTAU(JL,JK,JAER)

!	if ((kstep == kstart+1) .and. (ityp == 1) .and. (jk == klev)) then
!	  print 9001, JL,JK,JAER,INAER(JAER),ITYP,IBIN,IRH(JL,JK),KWAVL,IBIN,&
!	    & ALF_SS(IRH(JL,JK),KWAVL,IBIN),&
!	    & PAEROP(JL,JK,JAER),PAERMSS(JL,JK,JAER),PAERTAU(JL,JK,JAER),&
!	    & ZAERDP(JL),PAERTAUT(JL,JAER)
!9001      format(1x,'AerBdgtMss:',9I4,6E12.5)
!	endif

      ENDDO
      IF (LLPRINT .AND. (PCFLX(KIDIA,JAER) /= 0._JPRB) ) THEN
        WRITE(UNIT=NULOUT,FMT='(1x,''BDGTMSS0'',4I3,5E12.5)') KSTEP,KIDIA,JK,&
          & JAER,PAEROP(KIDIA,JK,JAER),PDZ(KIDIA,JK),PAERMSS(KIDIA,JK,JAER),PAERTAU(KIDIA,JK,JAER),PAERTAUT(KIDIA,JAER)
      ENDIF  
    ENDDO

!-- print total optical thickness bin by bin

    if ((kstep == kstart+1) .and. (jk == klev)) then
      DO JL=KIDIA,KFDIA
        print 9002, JL,JAER,INAER(JAER),ITYP,IBIN,IRH(JL,JK),KWAVL,IBIN,&
          & ALF_SS(IRH(JL,JK),KWAVL,IBIN), PAERMSST(JL,JAER), PAERTAUT(JL,JAER)
9002      format(1x,'AerBdgtMss:',8I4,6E12.5)
      ENDDO
    endif


    DO JL=KIDIA,KFDIA
      PAERTAUI(JL)=PAERTAUI(JL)+PAERTAUT(JL,JAER)
    ENDDO
  ENDDO
ENDIF


! Watch out the optical properties for this inversion below from optical thickness to mmr might not be 
! correct anymore

! BEN
IF (KWHAT == 2) THEN 
!-- inputs PCAERO are optical thicknesses at 0.55 microns. From those
! get aerosol mass in kg/kg

!-- define RH index from "clear-sky" (not yet!) relative humidity
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      DO JTAB=1,12
        IF (PRHCL(JL,JK)*100. > RRHTAB(JTAB)) THEN
          IRH(JL,JK)=JTAB
        ENDIF
      ENDDO
    ENDDO
  ENDDO

  PAERTAUI(KIDIA:KFDIA)=0._JPRB

  DO JAER=1,KAERO
    PAERMSST(KIDIA:KFDIA,JAER)=0._JPRB
    PAERTAUT(KIDIA:KFDIA,JAER)=0._JPRB

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        
        ITYP=INAER(JAER)/10
        IBIN=INAER(JAER)-ITYP*10
!-- ITYP is the aerosol type 1:SS,   2:DD,   3:OM,   4:BC,   5:SU,   6:SU     
!   IBIN is the bin index: 1-3:SS, 1-3:DD,   1:OM
        IF (ITYP == 1) THEN
          ZALF(JAER)=ALF_SS(IRH(JL,JK),KWAVL,IBIN)
        ELSEIF (ITYP == 2) THEN
          ZALF(JAER)=ALF_DD(IBIN,KWAVL)
        ELSEIF (ITYP == 3) THEN
          ZALF(JAER)=ALF_OM(IRH(JL,JK),KWAVL)
        ELSEIF (ITYP == 4) THEN
          ZALF(JAER)=ALF_BC(KWAVL)
        ELSEIF (ITYP == 5 .OR. ITYP == 6) THEN
          ZALF(JAER)=ALF_SU(IRH(JL,JK),KWAVL)
        ENDIF
!        write(nulout,*) 'OPTICAL PROPERTIES', ZALF(JAER) 

        PAERMSS(JL,JK,JAER)=0._JPRB

        PAERTAU(JL,JK,JAER)=PCAERO(JL,JK,JAER)
        PAERTAUT(JL,JAER)=PAERTAUT(JL,JAER)+PAERTAU(JL,JK,JAER)
        
        ZDP=PAPH(JL,JK)-PAPH(JL,JK-1)

        IF (ZALF(JAER) /= 0.0_JPRB .OR. ZDP /=0.0_JPRB ) THEN 
          PAERMSS(JL,JK,JAER)=PAERTAU(JL,JK,JAER)*RG/(ZDP*ZALF(JAER)*1000._JPRB)
        ENDIF

        PAERMSST(JL,JAER)  =PAERMSST(JL,JAER)+PAERMSS(JL,JK,JAER)
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      PAERTAUI(JL)=PAERTAUI(JL)+PAERTAUT(JL,JAER)
    ENDDO
  ENDDO
ENDIF
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_BDGTMSS',1,ZHOOK_HANDLE)
END SUBROUTINE AER_BDGTMSS

