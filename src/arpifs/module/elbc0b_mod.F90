MODULE ELBC0B_MOD

! Purpose :
! -------
!    Forcing a LAM model by another model: part 0B
!    - forcing by lateral boundary conditions
!    - pressure tendency coupling
!    - spectral nudging

! Interface :
! ---------
!    Empty.

! External :
! --------
!    None.

! Method :
! ------
!    See Documentation.

! Reference :
! ---------

! Author :
! ------
!    K. YESSAD (CNRM/GMAP) after YEMBICU, YEMDYN, YEMGT3B, SUEBICU, SUEDYN, SUESC2.

! Modifications :
! -------------
! Original : December 2010
! Daan Degrauwe: Feb 2012 Boyd biperiodization         
!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PERDIM   , ONLY : JPALFNM
USE YEMDIM   , ONLY : NBZONG   ,NBZONL, NBIPINCIX, NBIPINCIY
USE YOMDIM   , ONLY : NDGLG    ,NDGSAL   ,NDGENL   ,NDLON    ,NDGUNG   ,NDGUXG   , &
 & NDLUNG   ,NDLUXG   ,NSPEC2   ,NFLEVG   ,NPROMA   ,NGPBLKS   ,NFD2D    , &
 & NS3D     ,NFTHER   ,NFLEVL
USE YOMCT0   , ONLY : LNHDYN   ,LOUTPUT  ,NPRTRV   ,LRPLANE  ,LALLOPR
USE YOMDYNA  , ONLY : LNHX
USE YOMDYN   , ONLY : TSTEP
USE YOMGC    , ONLY : GM
USE YOMGEM   , ONLY : NSTAGP   ,NGPTOT   
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,MYLATS   ,NPTRFLOFF,MY_REGION_EW, &
 & MYSETV   ,NBSETSP
USE YOMGMV   , ONLY : YT0
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ_NL    ,YQ
USE ELBC0A_MOD,ONLY : NBICOU   ,NBICOT   ,NBICOQ   ,NBICOP   ,&
 & NBICPD   ,NBICVD   ,NBICNHX  ,LTENC    ,LALLTC   ,LQCPL    ,LESPCPL  ,&
 & NEFRSPCPL,SPNUDSP  ,SPNUDQ  ,LSPTENC

IMPLICIT NONE
SAVE

!=============================================================================

!      1.    TYPE DEFINITION
!            ---------------

! none for the time being

!=============================================================================

!      2.    DECLARATIONS
!            ------------

!      2.1   NGALEF and LECOBI

! NGALEF  : number of different coupling function alpha
! LECOBI  : T if there is coupling and biperiodicisation

INTEGER(KIND=JPIM) :: NGALEF
LOGICAL :: LECOBI

!      2.2   Relaxation coefficients

! EALFA        : relaxation coefficients alpha.
! EALFAL,EALFAM: derivatives of EALFA
! NFALFA       : array for fields numbering

REAL(KIND=JPRB),ALLOCATABLE:: EALFA(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: EALFAL(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: EALFAM(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NFALFA(:)

!      2.3   Control frequency of LBC

! NEFRCL   : frequency of updating the lateral boundary coupling fields.
!            The LBC fields will be updated every NEFRCL time steps.
! NDIMCPL  : number of GFL fields with true LCOUPLING attribute.
! TEFRCL   : time interval between two updatings of the lateral boundary fields

INTEGER(KIND=JPIM) :: NEFRCL
INTEGER(KIND=JPIM) :: NDIMCPL
REAL(KIND=JPRB) :: TEFRCL

!      2.4   Other variables for grid-point coupling

! NEDLST         : Nb. of points in E+I area (DM-local var.)
! EALFAGT3,GMGT3 : ALFA (relax. coef.) and GM array of coupling points
! NLATGPP,NLONGPP: global lat,lon indx of a jproma,jgpblks point in gp-space
! GMVCPL, GMVSCPL, GFLCPL: buffers containing the LBC for GMV, GMVS, GFL

INTEGER(KIND=JPIM) :: NEDLST
REAL(KIND=JPRB),ALLOCATABLE:: EALFAGT3(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GMGT3(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NLATGPP(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NLONGPP(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GMVCPL(:,:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GMVSCPL(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GFLCPL(:,:,:,:)

!      2.5   Other variables for spectral nudging

! NEDLSTSP   : Nb. of spectral coefficients in spectral buffer
! GT3SPBUF   : buffer for spectral boundary fields
! LSPNUSPDL  : .TRUE. if spectral nudging on Ps is relevent on this MPI task
! NOFFGT3BSP : Supposed to be half the size of GT3SPBUF (which contains 2 sets of fields)
! RNUDTFRAC  : Time fraction for spectral nudging
! LNUDSPGFL  : An array to control if any spectral GFL, for nudging

INTEGER(KIND=JPIM) :: NEDLSTSP
REAL(KIND=JPRB),ALLOCATABLE :: GT3SPBUF(:)
LOGICAL :: LSPNUSPDL
INTEGER(KIND=JPIM) :: NOFFGT3BSP
REAL(KIND=JPRB) :: RNUDTFRAC
LOGICAL, ALLOCATABLE :: LNUDSPGFL(:)

!=============================================================================

CONTAINS

!      3.    SET-UP

SUBROUTINE SUELBC0B

!--------------------------------------------------------------------------
! Sets-up part 0B of forcing a LAM model by another model
!--------------------------------------------------------------------------

!--------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZEPA(JPALFNM)
REAL(KIND=JPRB),ALLOCATABLE :: ZB(:,:,:),ZEALP(:),ZREPA(:),ZEALFA(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZGP(:,:,:),ZSPM(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE :: INEAL(:),INNAL(:),INMAL(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: IBICO(:)

INTEGER(KIND=JPIM) :: IENDLON, ISTLON, IBZONGL, ILONG, IPROMA, IGPBLKS,IGPTOT
INTEGER(KIND=JPIM) :: IA, IGLG, IIA, IJA, IROF, ISUP, IW, IW_TENC, IWS, IDLST, ICPL, IND
INTEGER(KIND=JPIM) :: JFLD, JGFL, JK, JA, JIA, JJA, JLON, JGL, JGPBLKS, JROMA
INTEGER(KIND=JPIM) :: IWS_TENC

REAL(KIND=JPRB) :: ZA, ZE, ZEPS, ZO, ZRZONG, ZRZONL, ZT, ZXA, ZYA, ZDIV, ZREM
REAL(KIND=JPRB) :: ZEPS2=1.E-10_JPRB

!--------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "ereespe.intfb.h"
#include "esperee.intfb.h"
#include "posnam.intfb.h"
#include "fctez.h"
  
#include "nemelbc0b.h"
    
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELBC0B_MOD:SUELBC0B',0,ZHOOK_HANDLE)
!--------------------------------------------------------------------------

!--------------------------------------------------------------------------

!      Part A: default values.

! * Relaxation coefficients
ZEPA(:)=2.16_JPRB
ZEPA(3)=5.52_JPRB

! * Control frequency of LBC
TEFRCL=TSTEP

!--------------------------------------------------------------------------

!      Part B: namelist reading.

CALL POSNAM(NULNAM,'NEMELBC0B')
READ(NULNAM,NEMELBC0B)

!--------------------------------------------------------------------------

!      Part C: checkings, modify values.

! * C1: Calculation of IGALFU, IBICO, LECOBI.

! * calculation of IGALFU=maximum number of coupled fields
!   (for variables U,ln(prehyds), thermodynamic variables, and "q").
!   Last +1 is for GFL variables that are all coupled as Q variable.
IGALFU = 2 + MAX(1,NFTHER) + 1

ALLOCATE(IBICO(IGALFU))
IBICO(1)=NBICOU
IBICO(2)=NBICOT
IBICO(3)=NBICOQ
IBICO(4)=NBICOP
IF (LNHDYN) THEN
  IBICO(5)=NBICPD
  IBICO(6)=NBICVD
  IF(LNHX) IBICO(7)=NBICNHX
ENDIF

IF((NBZONL /= 0).OR.(NBZONG /= 0).OR.(NDLUXG /= NDLON).OR.(NDGUXG /= NDGLG)) THEN
  LECOBI=.TRUE.
ELSE
  LECOBI=.FALSE.
ENDIF

NGALEF=0
IF (LECOBI) THEN
  IF( ANY(IBICO(1:IGALFU) == 1) ) NGALEF=1
  DO JFLD=1,IGALFU
    IF (IBICO(JFLD) == 2) NGALEF=NGALEF+1
  ENDDO
ENDIF

! * C2: Relaxation coefficients EALFA, EALFAL, EALFAM, NFALFA (former SUEBICU).

ALLOCATE(EALFA(NGPTOT+1,NGALEF))
IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'EALFA    ',SIZE(EALFA    ),SHAPE(EALFA    )
ALLOCATE(EALFAL(NGPTOT,NGALEF))
IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'EALFAL    ',SIZE(EALFAL    ),SHAPE(EALFAL    )
ALLOCATE(EALFAM(NGPTOT,NGALEF))
IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'EALFAM    ',SIZE(EALFAM    ),SHAPE(EALFAM    )
ALLOCATE(NFALFA(IGALFU))
IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'NFALFA   ',SIZE(NFALFA   ),SHAPE(NFALFA   )

IF (LECOBI) THEN

  ! * C2.1: allocations, modify default values.

  ALLOCATE(ZREPA(NGALEF))
  ALLOCATE(ZEALP(NGALEF))
  ALLOCATE(ZEALFA(NDLON,NGALEF,NDGLG))
  ALLOCATE(INEAL(NGALEF))
  ALLOCATE(INNAL(NGALEF))
  ALLOCATE(INMAL(NGALEF))
  ALLOCATE(ZB(NBZONL+1,NBZONG+1,NGALEF))

  INEAL(1)=2
  INNAL(1)=3
  INMAL(1)=1
  ZREPA(1)=ZEPA(1)
  NFALFA=1
  ZEPS=1.E-4_JPRB
  ISUP=100
  IBZONGL=MAX(NBZONL-NBIPINCIX,NBZONG-NBIPINCIY)

  IF( ANY(IBICO(1:IGALFU) == 2) ) THEN
    IF( ANY(IBICO(1:IGALFU) == 1) ) THEN
      IFLD=1
    ELSE
      IFLD=0
    ENDIF
    DO JFLD=1,IGALFU
      IF ( IBICO(JFLD) == 2 ) THEN
        IFLD=IFLD+1
        INEAL(IFLD)=2
        INNAL(IFLD)=3
        INMAL(IFLD)=1
        ZREPA(IFLD)=ZEPA(JFLD)
        NFALFA(JFLD)=IFLD
      ENDIF
    ENDDO
  ENDIF

  ! * C2.2: reset INNAL to ensure convergence.

  IF (IBZONGL>=11 .AND. IBZONGL<=26) THEN
    INNAL(:)=2
    WRITE(NULOUT,*) 'INNAL FORCED TO 2 FOR CONVERGENCE'
  ELSEIF (IBZONGL>=27) THEN
    INNAL(:)=1
    WRITE(NULOUT,*) 'INNAL FORCED TO 1 FOR CONVERGENCE'
  ENDIF

  ! * C2.3: compute auxilary variables ZRZONL, ZRZONG, ZEALP.

  IF (NBZONL > NBIPINCIX) THEN
    ZRZONL=1.0_JPRB/REAL(NBZONL-NBIPINCIX,JPRB)
  ENDIF
  IF (NBZONG > NBIPINCIY) THEN
    ZRZONG=1.0_JPRB/REAL(NBZONG-NBIPINCIY,JPRB)
  ENDIF
  DO JFLD =1,NGALEF
    ZEALP(JFLD)=&
     & REAL((INMAL(JFLD)+INNAL(JFLD))**(INMAL(JFLD)+INNAL(JFLD)),JPRB)/&
     & REAL((INNAL(JFLD)**INNAL(JFLD))*(INMAL(JFLD)**INMAL(JFLD))*INEAL(JFLD))
    IF((ZREPA(JFLD) > -2.0_JPRB).AND.(ZREPA(JFLD) < 2.0_JPRB))THEN
      WRITE(UNIT=NULOUT,FMT='("ERROR ZREPA CANT BE",F5.2)')ZREPA(JFLD)
      CALL ABOR1('SUELBC0B: ZREPA MUST HAVE A VALUE STRICTLY BETWEEN -2.0 AND 2.0')
    ENDIF
  ENDDO
  
  ! * C4.5: compute ZEALFA.

  ZEALFA(NDLUNG+NBZONL:NDLUXG-NBZONL,1:NGALEF,NDGUNG+NBZONG:NDGUXG-NBZONG)=0.0_JPRB
  ZEALFA(1:NDLON,1:NGALEF,1:NDGUNG-1)=1.0_JPRB
  ZEALFA(1:NDLON,1:NGALEF,NDGUXG+1:NDGLG)=1.0_JPRB
  ZEALFA(1:NDLUNG-1,1:NGALEF,NDGUNG:NDGUXG)=1.0_JPRB
  ZEALFA(NDLUXG+1:NDLON,1:NGALEF,NDGUNG:NDGUXG)=1.0_JPRB

  ! * C2.5: compute ZEALFA in the relaxation area.

  IF ((NBZONL > 0).OR.(NBZONG > 0))THEN

    ! Compute ZB

    DO JFLD =1,NGALEF

      IF (NBZONL > 0) THEN
        DO JA=2,NBZONL
          ZA=REAL(JA-1,JPRB)*ZRZONL
          IF(ZREPA(JFLD) <= -2.0_JPRB) THEN
            ZEPA(JFLD)=-ZREPA(JFLD)
            ZB(JA,NBZONG+1,JFLD)=FEZBM(ZA,ZEPA(JFLD))
          ELSE
            ZB(JA,NBZONG+1,JFLD)=FEZBP(ZA,ZREPA(JFLD))
          ENDIF
        ENDDO
      ENDIF

      IF (NBZONG > 0) THEN
        DO JA=2,NBZONG
          ZA=REAL(JA-1,JPRB)*ZRZONG
          IF(ZREPA(JFLD) <= -2.0_JPRB) THEN
            ZEPA(JFLD)=-ZREPA(JFLD)
            ZB(NBZONL+1,JA,JFLD)=FEZBM(ZA,ZEPA(JFLD))
          ELSE
            ZB(NBZONL+1,JA,JFLD)=FEZBP(ZA,ZREPA(JFLD))
          ENDIF
        ENDDO
      ENDIF

        IF (NBZONL > 0) THEN
          DO JA=2,NBZONL
            ! relaxation function is 1 in 1:NBIPINCIX
            IF (JA<=NBZONL-NBIPINCIX) THEN
              ZA=REAL(JA-1,JPRB)*ZRZONL
              IF(ZREPA(JFLD) <= -2.0_JPRB) THEN
                ZMREPA(JFLD)=-ZREPA(JFLD)
                ZB(JA,NBZONG+1,JFLD)=FEZBM(ZA,ZMREPA(JFLD))
              ELSE
                ZB(JA,NBZONG+1,JFLD)=FEZBP(ZA,ZREPA(JFLD))
              ENDIF
            ELSE
              ZB(JA,NBZONG+1,JFLD)=1._JPRB
            ENDIF
          ENDDO
        ENDDO
      ENDIF

        IF (NBZONG > 0) THEN
          DO JA=2,NBZONG
            ! relaxation function is 1 in 1:NBIPINCIX
            IF (JA<=NBZONG-NBIPINCIY) THEN
              ZA=REAL(JA-1,JPRB)*ZRZONG
              IF(ZREPA(JFLD) <= -2.0_JPRB) THEN
                ZMREPA(JFLD)=-ZREPA(JFLD)
                ZB(NBZONL+1,JA,JFLD)=FEZBM(ZA,ZMREPA(JFLD))
              ELSE
                ZB(NBZONL+1,JA,JFLD)=FEZBP(ZA,ZREPA(JFLD))
              ENDIF
            ELSE
              ZB(NBZONL+1,JA,JFLD)=1._JPRB
            ENDIF
          ENDDO
        ENDIF

        IF ((NBZONL > 0).AND.(NBZONG > 0)) THEN
          DO JIA=2,NBZONL
            IF (JIA<=NBZONL-NBIPINCIX) THEN
              ZXA=REAL(JIA-1,JPRB)*ZRZONL
              DO JJA=2,NBZONG
                IF (JJA<=NBZONG-NBIPINCIY) THEN
                  ZYA=REAL(JJA-1,JPRB)*ZRZONG
                  ZA=MAX(ZXA,ZYA)
                  ZO=ZA
                  DO JK=1,ISUP
                    ZE=FEZE(ZA,ZEALP(JFLD),INNAL(JFLD),INMAL(JFLD))
                    ZA=(ZXA**ZE+ZYA**ZE)**(1.0_JPRB/ZE)
                    ZT=ABS(ZA-ZO)/ZO
                    IF (ZT <= ZEPS) EXIT
                    IF (JK == ISUP) THEN
                      WRITE(NULOUT,*) 'NO CONVERGENCE FOR EALFA'
                      CALL ABOR1('SUELBC0B: NO CONVERGENCE FOR EALFA')
                    ENDIF
                    ZA=0.5_JPRB*(ZA+ZO)
                    ZO=ZA
                  ENDDO
                  IF(ZREPA(JFLD) <= -2.0_JPRB) THEN
                    ZMREPA(JFLD)=-ZREPA(JFLD)
                    ZB(JIA,JJA,JFLD)=FEZBM(ZA,ZMREPA(JFLD))
                  ELSE
                    ZB(JIA,JJA,JFLD)=FEZBP(ZA,ZREPA(JFLD))
                  ENDIF
                ELSE
                  ZB(JIA,JJA,JFLD)=1._JPRB
                ENDIF
              ENDDO
            ELSE
              DO JJA=2,NBZONG
                ZB(JIA,JJA,JFLD)=1._JPRB
              ENDDO
            ENDIF
          ENDDO
        ENDIF

    DO JFLD=1,NGALEF

      IF (NBZONG > 0)THEN
        DO JLON=NDLUNG+NBZONL,NDLUXG-NBZONL
          ZEALFA(JLON,JFLD,NDGUNG)=1.0_JPRB
          DO JGL=NDGUNG+1,NDGUNG+NBZONG-1
            IA=NDGUNG+NBZONG+1-JGL
            ZEALFA(JLON,JFLD,JGL)=ZB(NBZONL+1,IA,JFLD)
          ENDDO
          ZEALFA(JLON,JFLD,NDGUXG)=1.0_JPRB
          DO JGL=NDGUXG-NBZONG+1,NDGUXG-1
            IA=JGL-NDGUXG+NBZONG+1
            ZEALFA(JLON,JFLD,JGL)=ZB(NBZONL+1,IA,JFLD)
          ENDDO
        ENDDO
      ENDIF

      IF(NBZONL > 0)THEN
        DO JGL=NDGUNG+NBZONG,NDGUXG-NBZONG
          ZEALFA(NDLUNG,JFLD,JGL)=1.0_JPRB
          DO JLON=NDLUNG+1,NDLUNG+NBZONL-1
            IA=NDLUNG+NBZONL+1-JLON
            ZEALFA(JLON,JFLD,JGL)=ZB(IA,NBZONG+1,JFLD)
          ENDDO
          ZEALFA(NDLUXG,JFLD,JGL)=1.0_JPRB
          DO JLON=NDLUXG-NBZONL+1,NDLUXG-1
            IA=JLON-NDLUXG+NBZONL+1
            ZEALFA(JLON,JFLD,JGL)=ZB(IA,NBZONG+1,JFLD)
          ENDDO
        ENDDO
      ENDIF

  ENDDO ! JFLD
  
  ! * C4.6: compute EALFA_GMV, EALFA_GMVS, EALFA_GFL, EALFA_TENC from ZEALFA.

    ENDDO

  ENDIF

  ! * C2.6: compute EALFA from ZEALFA.

  DO JFLD=1,NGALEF
    IROF=1
    DO JGL=1,NDGENL
      IGLG=MYLATS(JGL)
      ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
      IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
      DO JLON=ISTLON,IENDLON
        EALFA(IROF,JFLD)=ZEALFA(JLON,JFLD,IGLG)
        IROF=IROF+1
      ENDDO
    ENDDO
  ENDDO

  ! * C2.7: compute derivatives of EALFA.

  IF (LRPLANE) THEN
    ALLOCATE(ZSPM(NGALEF,NSPEC2))
    ALLOCATE(ZGP(NGPTOT,NGALEF,3))
    ZGP(1:NGPTOT,1:NGALEF,1)=EALFA(1:NGPTOT,1:NGALEF) 
    CALL EREESPE(NGALEF,NGALEF,ZSPM,ZGP(1,1,1))
    CALL ESPEREE(NGALEF,NGALEF,ZSPM,ZGP(1,1,1),PREELL=ZGP(1,1,2),PREELM=ZGP(1,1,3))
    EALFAL(1:NGPTOT,1:NGALEF)=ZGP(1:NGPTOT,1:NGALEF,2)
    EALFAM(1:NGPTOT,1:NGALEF)=ZGP(1:NGPTOT,1:NGALEF,3)
    DEALLOCATE(ZGP)
    DEALLOCATE(ZSPM)
    DO JFLD=1,NGALEF
      DO JLON=1,NGPTOT
        IF (EALFA(JLON,JFLD) == 1.0_JPRB.OR.EALFA(JLON,JFLD) == 0.0_JPRB) THEN
          EALFAL(JLON,JFLD) = 0.0_JPRB
          EALFAM(JLON,JFLD) = 0.0_JPRB
        ELSEIF (EALFA(JLON,JFLD) > 1.0_JPRB.OR.EALFA(JLON,JFLD) < 0.0_JPRB) THEN
          CALL ABOR1('SUELBC0B: EALFA IS OUT OF [0,1]')
        ENDIF
      ENDDO
    ENDDO
  ENDIF

  ! * C2.8: deallocations.

  IF (ALLOCATED(ZEALP)) DEALLOCATE(ZEALP)
  IF (ALLOCATED(ZREPA)) DEALLOCATE(ZREPA)
  IF (ALLOCATED(ZEALFA)) DEALLOCATE(ZEALFA)
  IF (ALLOCATED(INEAL)) DEALLOCATE(INEAL)
  IF (ALLOCATED(INNAL)) DEALLOCATE(INNAL)
  IF (ALLOCATED(INMAL)) DEALLOCATE(INMAL)
  IF (ALLOCATED(ZB)) DEALLOCATE(ZB)

ENDIF ! LECOBI

IF (ALLOCATED(IBICO)) DEALLOCATE(IBICO)

! * C3: Control frequency of LBC

! TEFRCL, NEFRCL:
IF (TSTEP > ZEPS) THEN
  ZDIV = TEFRCL/TSTEP
  ZREM = ZDIV - REAL(NINT(ZDIV),JPRB)
  ! 1 second/coupling-interval error is tolerated
  IF(ABS(ZREM) >= 1._JPRB/TSTEP) THEN
    WRITE(UNIT=NULOUT,FMT='('' TEFRCL MUST BE A MULTIPLE '',''OF TSTEP'')')
    CALL ABOR1('SUELBC0B: TEFRCL MUST BE A MULTIPLE OF TSTEP')
  ELSE
    NEFRCL=NINT(TEFRCL/TSTEP)
  ENDIF
ELSE
  NEFRCL=1
ENDIF

! Test number coupling fields
ICPL=0
DO JGFL=1,YGFL%NUMFLDS
  IF (YGFLC(JGFL)%NCOUPLING==1.OR.YGFLC(JGFL)%NCOUPLING==-1) THEN
    ICPL=ICPL+1
  ENDIF
ENDDO
NDIMCPL=ICPL

! * C4: Other variables for grid-point coupling

! * C4.1: Allocation and computation of NLONGPP, NLATGPP.

ALLOCATE(NLONGPP(NPROMA,NGPBLKS))
IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'NLONGPP ',SIZE(NLONGPP ),SHAPE(NLONGPP )
ALLOCATE(NLATGPP(NPROMA,NGPBLKS))
IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'NLATGPP ',SIZE(NLATGPP ),SHAPE(NLATGPP )

NLATGPP(:,:)=-99999
NLONGPP(:,:)=-99999
IPROMA=0
IGPBLKS=1
DO JGL=NDGSAL,NDGENL
  IGLG=MYLATS(JGL)
  DO JLON=1,NONL(NPTRFLOFF+JGL,MY_REGION_EW)
    ILONG=NSTA(NPTRFLOFF+JGL,MY_REGION_EW)+JLON-1
    IPROMA=IPROMA+1
    IF (IPROMA > NPROMA) THEN
      IPROMA=1
      IGPBLKS=IGPBLKS+1
    ENDIF
    NLATGPP(IPROMA,IGPBLKS)=IGLG
    NLONGPP(IPROMA,IGPBLKS)=ILONG
  ENDDO
ENDDO
IF (IGPBLKS /= NGPBLKS) CALL ABOR1("SUELBC0B: CONFLICT IN NGPBLKS")

! * C4.2: Computation of NEDLST.

NEDLST=0
DO JGL=NDGSAL,NDGENL
  IGLG=MYLATS(JGL)
  DO JLON=1,NONL(NPTRFLOFF+JGL,MY_REGION_EW)
    ILONG=NSTA(NPTRFLOFF+JGL,MY_REGION_EW)+JLON-1
    IF (ILONG <= NBZONL .OR. ILONG > NDLUXG-NBZONL &
     & .OR. IGLG <= NBZONG .OR. IGLG > NDGUXG-NBZONG) THEN
      ! point is outside C-zone==>it shouldbe coupled
      NEDLST=NEDLST+1
    ENDIF
  ENDDO
ENDDO

! * C4.3: Allocation and computation of GMGT3 and EALFAGT3.

ALLOCATE(GMGT3(NEDLST))
IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'GMGT3 ',SIZE(GMGT3 ),SHAPE(GMGT3 )
ALLOCATE(EALFAGT3(NEDLST,NGALEF))
IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'EALFAGT3 ',SIZE(EALFAGT3 ),SHAPE(EALFAGT3 )

IGPTOT=0
IDLST=0
DO JGL=NDGSAL,NDGENL
  IGLG=MYLATS(JGL)
  DO JLON=1,NONL(NPTRFLOFF+JGL,MY_REGION_EW)
    ILONG=NSTA(NPTRFLOFF+JGL,MY_REGION_EW)+JLON-1
    IGPTOT=IGPTOT+1
    IF (ILONG <= NBZONL .OR. ILONG > NDLUXG-NBZONL &
     & .OR. IGLG <= NBZONG .OR. IGLG > NDGUXG-NBZONG) THEN
      ! point is outside C-zone==>it shouldbe coupled
      IDLST=IDLST+1
      EALFAGT3(IDLST,:)=EALFA(IGPTOT,:)
      GMGT3(IDLST)=GM(IGPTOT)
    ENDIF
  ENDDO
ENDDO

! * C4.4: Allocation of GT3SPBUF, GMVCPL, GMVSCPL, GFLCPL.

IF (LQCPL) THEN
  IW=3
  IWS=3
ELSEIF (LTENC.AND.LALLTC) THEN
  IW=3
  IWS=2
ELSE
  IW=2
  IWS=2
ENDIF

ALLOCATE (GMVCPL(NEDLST,NFLEVG,YYTGMVCPL%NDIMT,IW)) 
IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'GMVCPL   ',SIZE(GMVCPL   ),SHAPE(GMVCPL   )
ALLOCATE (GFLCPL(NEDLST,NFLEVG,NDIMCPL,IW)) 
IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'GFLCPL   ',SIZE(GFLCPL   ),SHAPE(GFLCPL   )

! * C5: Other variables for spectral nudging

IWS_TENC=2

IF (LESPCPL) THEN
  NEDLSTSP=NSPEC2
  ILENGT3BSP=NSPEC2*2*(NS3D*NFLEVG+NFD2D)
  NOFFGT3BSP=NSPEC2*(NS3D*NFLEVL+NFD2D)
  RNUDTFRAC=SIGN(1._JPRB,TSTEP)/REAL(NEFRSPCPL,JPRB)
  LSPNUSPDL=(SPNUDSP > ZEPS2).AND.(MYSETV==NBSETSP)
ELSE
  NEDLSTSP=0
  ILENGT3BSP=0
  NOFFGT3BSP=0
  RNUDTFRAC=0._JPRB
  LSPNUSPDL=.FALSE.
ENDIF

IF (LESPCPL) THEN
  IF (LSPTENC) IWS_TENC=3
  ALLOCATE(GT3SPBUF(IWS_TENC*NOFFGT3BSP))
  IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'GT3SPBUF ',SIZE(GT3SPBUF ),SHAPE(GT3SPBUF )
  ALLOCATE(LNUDSPGFL(MAX(1,YGFL%NUMSPFLDS)))
  IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'LNUDSPGFL',SIZE(LNUDSPGFL),SHAPE(LNUDSPGFL)
  LNUDSPGFL(:)=.FALSE.
  IF ((SPNUDQ>ZEPS2).AND.YQ%MPSP>0.AND.YQ_NL%LSP) LNUDSPGFL(YQ%MPSP)=.TRUE.
ENDIF

!--------------------------------------------------------------------------

!      Part D: printings.

WRITE(NULOUT,*) ' --- PRINTINGS IN SUELBC0B --- '

! * D1: LECOBI and NGALEF.
WRITE(NULOUT,'('' LECOBI = '',L2,'' NGALEF = '',I6)') LECOBI,NGALEF

! * D2: Relaxation coefficients EALFA, EALFAL, EALFAM, NFALFA.
IF (LECOBI) THEN
  IF (LOUTPUT) THEN
    DO JFLD=1,NGALEF
      WRITE(UNIT=NULOUT,FMT=' (''JFLD = '',I3)') JFLD
      WRITE(UNIT=NULOUT,FMT=' (''EALFA FOR JFLD'')')
      DO JGL=1,NDGENL,100 
        IGLG=MYLATS(JGL)
        WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')&
         & (EALFA(JLON+NSTAGP(JGL),JFLD),JLON=1,NDLON,100)
      ENDDO
      IF (LRPLANE) THEN
        WRITE(UNIT=NULOUT,FMT=' (''EALFAL FOR JFLD'')')
        DO JGL=1,NDGENL,100
          IGLG=MYLATS(JGL)
          WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')&
           & (EALFAL(JLON+NSTAGP(JGL),JFLD),JLON=1,NDLON,100)
        ENDDO
        WRITE(UNIT=NULOUT,FMT=' (''EALFAM FOR JFLD'')')
        DO JGL=1,NDGENL,100
          IGLG=MYLATS(JGL)
          WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')&
           & (EALFAM(JLON+NSTAGP(JGL),JFLD),JLON=1,NDLON,100)
        ENDDO
      ENDIF
    ENDDO
  ENDIF
ENDIF

! * D3: Control frequency of LBC.
WRITE(UNIT=NULOUT,FMT='('' TEFRCL = '',F10.1,'' NEFRCL = '',I4,'' NDIMCPL = '',I4)') &
 & TEFRCL,NEFRCL,NDIMCPL

! * D4: Other variables for grid-point coupling.
WRITE(UNIT=NULOUT,FMT='(''NEDLST = '',I8)') NEDLST

! * D5: Other variables for spectral nudging.
WRITE(UNIT=NULOUT,FMT='(''NEDLSTSP = '',I8)') NEDLSTSP

WRITE(NULOUT,*) ' '

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELBC0B_MOD:SUELBC0B',1,ZHOOK_HANDLE)
END SUBROUTINE SUELBC0B

SUBROUTINE DEALLOCATE_ELBC0B

!--------------------------------------------------------------------------
! deallocates 'ELBC0B' arrays
!--------------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELBC0B_MOD:DEALLOCATE_ELBC0B',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (ALLOCATED(EALFA   )) DEALLOCATE(EALFA)
IF (ALLOCATED(EALFAL  )) DEALLOCATE(EALFAL)
IF (ALLOCATED(EALFAM  )) DEALLOCATE(EALFAM)
IF (ALLOCATED(NFALFA  )) DEALLOCATE(NFALFA)
IF (ALLOCATED(GMVCPL  )) DEALLOCATE(GMVCPL)
IF (ALLOCATED(GMVSCPL )) DEALLOCATE(GMVSCPL)
IF (ALLOCATED(GFLCPL  )) DEALLOCATE(GFLCPL)
IF (ALLOCATED(NLATGPP )) DEALLOCATE(NLATGPP)
IF (ALLOCATED(NLONGPP )) DEALLOCATE(NLONGPP)
IF (ALLOCATED(EALFAGT3)) DEALLOCATE(EALFAGT3)
IF (ALLOCATED(GMGT3   )) DEALLOCATE(GMGT3)
IF (ALLOCATED(GT3SPBUF)) DEALLOCATE(GT3SPBUF)
IF (ALLOCATED(LNUDSPGFL)) DEALLOCATE(LNUDSPGFL)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELBC0B_MOD:DEALLOCATE_ELBC0B',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLOCATE_ELBC0B

!=============================================================================

END MODULE ELBC0B_MOD
