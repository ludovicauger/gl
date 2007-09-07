SUBROUTINE ECHKEVO(KSTEP,PSTEP)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGLL    ,NDLON    ,NFLEVG   ,NFTHER   ,&
 & NFLSUR   ,NSPEC2   ,NDGSAL   ,NDGENL  
USE YOMLUN   , ONLY : NULUSR3
USE YOMCT0   , ONLY : CNMEXP   ,NSTOP    ,LELAM    ,NPROC    ,NPRGPNS
USE YOMCT2   , ONLY : NSTAR2
USE YOMOP    , ONLY : CNMCA
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMGEM   , ONLY : NSTAGP   ,NGPTOTG  ,NTSTAGP  ,NGPTOT  
USE YOMGC    , ONLY : GELAM    ,GELAT    ,GM       ,GNORDL   ,GNORDM
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSP     ,&
 & SPUB     ,SPVB  
USE YOMCHK   , ONLY : LECHKTND ,LECHKPS  ,NXCHK    ,NYCHK    ,NNFCHK   ,&
 & TENDCHK  ,NFRQCHK  ,NFLDCHK  ,NGPCHK   ,NLENCHK  ,NCHKTEND  
USE YOMMP    , ONLY : MYPROC   ,MY_REGION_EW   ,NONL     ,MYLATS   ,NPTRFLOFF ,&
 & NPRCIDS  
USE YOMTAG   , ONLY : MTAGDISTGP
USE MPL_MODULE

#ifdef DOC

!**** *ECHKEVO*  Writes certain gridpoint values and horizontal RMS tendencies
!                to file for diagnostics. (works from global spectral arrays)

!                !!! Currently GFL fields are not done !!!

!     Purpose.
!     --------
!     Time evolution diagnostics

!**   Interface.
!     ----------
!        *CALL* *ECHKEVO(KSTEP,PSTEP)*

!        Explicit arguments :
!        --------------------
!        KSTEP: current step
!        PSTEP: timestep

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------

!     Externals.
!     ----------
!       SPEREE/ESPEREE, SPEUV/ESPVDDUV : inverse spectral transforms

!     Reference.
!     ----------
!       ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!       Gabor Radnoti GMAP/MICECO

!     Modifications.
!     --------------
!        Original : 92-12-24
!        D. Giard : 94-09-15 computing mean absolute tendency
!                            YEMCTEND moved to YEMCHK
!        D. Giard : 95-02-20 tendency diagnostics optional (LECHKTND)
!        D. Giard : 95-04-13 correction for pole points
!        L. Isaksen : 95-06-06 reordering of spectral arrays
!        D. Giard : 95-12-04 LECHKPS to get Ps instead of ln(Ps)
!        D. Giard : 96-01-29 more informations about geometry
!        G. Ganev : 98-04-29 bug in call ESPVDUV: missing CDCONF
!        K. Yessad : 98-08-10 removal of LRPOLE option
!        M. Zitouni : 98-11-23 SM and DM versions
!        D. Giard : 00-08-24 correction for ARPEGE/DM; unified routine
!        Modified : 00-09-01 D.Dent: convert from MPE to MPL
!        C. Fisher,L. Gaytandjieva: 01-04-02 update for aladin AL15(ntstagp)
!                   - reset nchktend to optimized value for DM
!                   - allocate tendchk here instead of suallo
!        R. El Khatib : 01-08-07 Pruning options
!        O.Spaniel    : 03-04-15 cleaning-empty interface
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K.YESSAD (Jan 2004): remove the old passive scalars.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
REAL(KIND=JPRB)                  :: PSTEP ! UNDETERMINED INTENT

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZDIAG(NLENCHK),ZGEOM(5*NGPCHK+1)
REAL(KIND=JPRB) :: ZSPEC(NSPEC2),ZSPVOR(1,NSPEC2),ZSPDIV(1,NSPEC2)
REAL(KIND=JPRB) :: ZREEL(NGPTOT),ZREDU(NGPTOT)
REAL(KIND=JPRB) :: ZUVR(NGPTOT,2,1)
REAL(KIND=JPRB) :: ZSPMEANU(1),ZSPMEANV(1)
REAL(KIND=JPRB) :: ZGEOML(5*NGPCHK+1),ZDIAGL(NLENCHK+1)

REAL(KIND=JPRB) :: ZSUMA, ZSUMR

INTEGER(KIND=JPIM) :: IDATEF(11),IDOC(7+NFLDCHK+2*NGPCHK)
INTEGER(KIND=JPIM) :: IXCHK(NGPCHK),IYCHK(NGPCHK)

CHARACTER :: CLFNAM*16,CLF1*5,CLF2*4,CLF3*7,CLNOMA*16,CLNSTEP*4

INTEGER(KIND=JPIM) :: IERR, IFLD, IGPCHK,&
 & ILENR, ILEV, ILLCHK, &
 & ILLPCHK, ILOSP, INBARI, INBARP, IND, &
 & INIMES, INR, INZ, &
 & IREP, &
 & ITYP, J, JF, JGL, JLON, &
 & JPROC, JSE, IGPTOT, IGPCUM, ITAGR, ITAGS, &
 & ISNDR, IDEC, IGPLOC  

LOGICAL :: LLCOP, LLSPR
LOGICAL :: LLDONE, LLEXIST, LLWAIT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "esperee.intfb.h"
#include "espuv.intfb.h"
#include "speree.intfb.h"
#include "speuv.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECHKEVO',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!           0. Initial set up of local arrays
!              ------------------------------

ZDIAG(:)= 0.0_JPRB
ZGEOM(:)= 0.0_JPRB

! Reset NCHKTEND
IF (LECHKTND) THEN
  NCHKTEND= NFLDCHK*NDLON*(NDGENL - NDGSAL + 1)
ENDIF

! Allocate TENDCHK
IF(.NOT.ALLOCATED(TENDCHK)) THEN
  ALLOCATE(TENDCHK(NCHKTEND))
ENDIF

IGPCHK= 0
IGPLOC= 0
IGPCUM= 0
IXCHK(:)= 0
IYCHK(:)= 0
ZDIAGL(:)= 0.0_JPRB
ZGEOML(:)= 0.0_JPRB
IDEC= MYLATS(1)-1
DO J=1,NGPCHK
  DO JGL=1,NDGLL
    IF (NYCHK(J) == JGL+IDEC) THEN
      IGPCHK= IGPCHK+1
      IXCHK(IGPCHK)= NXCHK(J)
      IYCHK(IGPCHK)= NYCHK(J)-IDEC
    ENDIF
  ENDDO
ENDDO
ZDIAGL(NLENCHK+1)=REAL(IGPCHK,JPRB)

!     ------------------------------------------------------------------

!           1. Open output file at initial time step
!              -------------------------------------

IF (KSTEP == NSTAR2) THEN

  TENDCHK(:)=0.0_JPRB

  IF (MYPROC == 1) THEN

    ! Open file
    INIMES = 1
    INBARP = NSTOP+4
    INBARI = 0
    CLF1= 'ICMSH'
    CLF2= CNMEXP(1:4)
    CLF3= 'CHKOUT2'
    WRITE(CLFNAM,'(A5,A4,A7)') CLF1,CLF2,CLF3
    CALL FAITOU(IREP,NULUSR3,.TRUE.,CLFNAM,'UNKNOWN',&
     & .TRUE.,.TRUE.,INIMES,INBARP,INBARI,CNMCA)  

    ! Date
    IDATEF(1) = NINDAT/10000
    IDATEF(2) = (NINDAT-10000*IDATEF(1))/100
    IDATEF(3) = NINDAT-10000*IDATEF(1)-100*IDATEF(2)
    IDATEF(4) = NSSSSS/3600
    IDATEF(5) = 0
    IDATEF(6) = 1
    IDATEF(7) = 0
    IDATEF(8) = 0
    IDATEF(9) = 1
    IDATEF(10)= 0
    IDATEF(11)= 0
    CALL FANDAR(IREP,NULUSR3,IDATEF)

    ! Required diagnostics
    IDOC(1)= NFRQCHK
    IDOC(2)= NFLDCHK
    IDOC(3)= NGPCHK
    IDOC(4)= NFLEVG
    IDOC(5)= NFTHER
    IDOC(6)= 0
    !!! IDOC(6)= will be set to YGFL%NUMSPFLDS             !!!
    !!! when implementing the code for GFL variables       !!!

    ! Check conversion from ln(Ps) to Ps
    ILOSP= 0
    IF (LECHKPS) ILOSP= 1
    IDOC(7)= ILOSP
    LECHKPS= LECHKPS .AND. ILOSP > 0

    ! Fields and gridpoints
    DO JF=1,NFLDCHK
      IDOC(JF+7)= NNFCHK(JF)
    ENDDO
    DO J=1,NGPCHK
      IDOC(2*J-1+7+NFLDCHK)= NXCHK(J)
      IDOC(2*J  +7+NFLDCHK)= NYCHK(J)
    ENDDO
    CLNOMA='REDOCU0000000000'
    CALL FAISAN(IREP,NULUSR3,CLNOMA,IDOC,7+NFLDCHK+2*NGPCHK)

    ! Time-step
    CLNOMA='RESTEP0000000000'
    CALL FAISAN(IREP,NULUSR3,CLNOMA,PSTEP,1)

  ENDIF

  ! Geometry
  IGPTOT= 5*NGPCHK+1
  DO J=1,IGPCHK
    IF(LELAM) THEN
      INR= IXCHK(J)+NTSTAGP(IYCHK(J)) -1
    ELSE  
      INR= IXCHK(J)+NSTAGP(IYCHK(J))-1
    ENDIF 
    ZGEOML(J         )= GELAM (INR)
    ZGEOML(J+  NGPCHK)= GELAT (INR)
    ZGEOML(J+2*NGPCHK)= GM    (INR)
    ZGEOML(J+3*NGPCHK)= GNORDL(INR)
    ZGEOML(J+4*NGPCHK)= GNORDM(INR)
  ENDDO
  ZGEOML(IGPTOT)=REAL(IGPCHK,JPRB)

  ! Processor communication and file writing
  IGPCUM= 0
  IF (MYPROC /= 1) THEN
    ! Sending information
    ITAGS= MTAGDISTGP + MYPROC
    IERR= 0
    CALL MPL_SEND(ZGEOML,KDEST=NPRCIDS(1),KTAG=ITAGS, &
     & CDSTRING='ECHKEVO:')  
  ELSE
    ! Gathering information
    DO J=1,IGPCHK
      ZGEOM(J         )= ZGEOML(J         )
      ZGEOM(J+  NGPCHK)= ZGEOML(J+  NGPCHK)
      ZGEOM(J+2*NGPCHK)= ZGEOML(J+2*NGPCHK)
      ZGEOM(J+3*NGPCHK)= ZGEOML(J+3*NGPCHK)
      ZGEOM(J+4*NGPCHK)= ZGEOML(J+4*NGPCHK)
    ENDDO
    IGPCUM= IGPCHK
    DO JPROC=1,NPRGPNS
      ITAGS= MTAGDISTGP + JPROC
      IERR= 0
      LLWAIT= .FALSE.
      LLEXIST= .FALSE.
      CALL MPL_PROBE(KSOURCE=JPROC,KTAG=ITAGS,LDWAIT=LLWAIT, &
       & LDFLAG=LLEXIST,CDSTRING='ECHKEVO:')  
      IF (LLEXIST) THEN
        IERR= 0
        ILENR= 0
        ISNDR= 0
        ITAGR= 0
        ILLCHK=5*NGPCHK+1
        CALL MPL_RECV(ZGEOML(1:ILLCHK),KSOURCE=NPRCIDS(JPROC),KTAG=ITAGS, &
         & KOUNT=ILENR,CDSTRING='ECHKEVO:')  
        IF (ILENR /= IGPTOT) CALL ABOR1('ECHKEVO/DM : LENGTH ERROR')
        IGPLOC= NINT(ZGEOML(IGPTOT))
        DO J=1,IGPLOC
          ZGEOM(J+IGPCUM         )= ZGEOML(J)
          ZGEOM(J+IGPCUM+  NGPCHK)= ZGEOML(J+  NGPCHK)
          ZGEOM(J+IGPCUM+2*NGPCHK)= ZGEOML(J+2*NGPCHK)
          ZGEOM(J+IGPCUM+3*NGPCHK)= ZGEOML(J+3*NGPCHK)
          ZGEOM(J+IGPCUM+4*NGPCHK)= ZGEOML(J+4*NGPCHK)
        ENDDO
      ENDIF
      IGPCUM= IGPCUM+IGPLOC
    ENDDO
    IF (IGPCUM /= NGPCHK) CALL ABOR1('ECHKEVO/DM : POINTS LOST')
    ! Writing information  
    ZGEOM(5*NGPCHK+1)= 0.0_JPRB
    CLNOMA='REGEOM0000000000'
    CALL FAISAN(IREP,NULUSR3,CLNOMA,ZGEOM,5*NGPCHK+1)

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!           2. Loop over 2d fields
!              -------------------

DO JF=1,NFLDCHK

  ! * 2.1: Preliminar initialisations

  LLCOP= .FALSE.
  LLSPR= .FALSE.

  ZREEL(:)=0.0_JPRB
  ZREDU(:)=0.0_JPRB

  ! * 2.2: Copy required spectral fields

  IFLD= NNFCHK(JF)
  ILEV= MOD(IFLD,NFLEVG)
  ITYP= 1 + (IFLD-1)/NFLEVG
  IF (ILEV == 0) ILEV= NFLEVG

  ! vorticity:
  IF (ITYP == 1) THEN
    LLCOP= .TRUE.
    LLSPR= .TRUE.
    DO JSE=1,NSPEC2
      ZSPEC(JSE)= SPVOR(ILEV,JSE)
    ENDDO

  ! divergence:
  ELSEIF (ITYP == 2) THEN
    LLCOP= .TRUE.
    LLSPR= .TRUE.
    DO JSE=1,NSPEC2
      ZSPEC(JSE)= SPDIV(ILEV,JSE)
    ENDDO

  ! u:
  ELSEIF (ITYP == 3) THEN
    IF (LELAM) THEN
      LLCOP= .TRUE.
      DO JSE=1,NSPEC2
        ZSPVOR(1,JSE)= SPVOR(ILEV,JSE)
        ZSPDIV(1,JSE)= SPDIV(ILEV,JSE)
      ENDDO
      ZSPMEANU(1)= SPUB(ILEV)
      ZSPMEANV(1)= SPVB(ILEV)
      CALL ESPUV(ZSPVOR,ZSPDIV,ZSPMEANU,ZSPMEANV,ZUVR) 
!rg      CALL EINV_TRANS(PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,&
!rg      &  PMEANU=ZSPMEANU,PMEANV=ZSPMEANV,&
!rg      &  KPROMA=NGPTOT,PGP=ZUVR)
      ZREEL(1:NGPTOT)=ZUVR(1:NGPTOT,1,1) 
      ZREDU(1:NGPTOT)=ZUVR(1:NGPTOT,2,1)     
    ELSE
      LLCOP=.TRUE.
      CALL SPEUV(SPVOR,SPDIV,ZREEL,ZREDU,NFLSUR,1,1)
    ENDIF

  ! v:
  ELSEIF (ITYP == 4) THEN
    IF (LELAM) THEN
      LLCOP= .TRUE.
      DO JSE=1,NSPEC2
        ZSPVOR(1,JSE)= SPVOR(ILEV,JSE)
        ZSPDIV(1,JSE)= SPDIV(ILEV,JSE)
      ENDDO
      ZSPMEANU(1)= SPUB(ILEV)
      ZSPMEANV(1)= SPVB(ILEV)
      CALL ESPUV(ZSPVOR,ZSPDIV,ZSPMEANU,ZSPMEANV,ZUVR)      
!rg      CALL EINV_TRANS(PSPVOR=ZSPVOR,PSPDIV=ZSPDIV,&
!rg      &  PMEANU=ZSPMEANU,PMEANV=ZSPMEANV,&
!rg      &  KPROMA=NGPTOT,PGP=ZUVR)
      ZREEL(1:NGPTOT)=ZUVR(1:NGPTOT,2,1)
      ZREDU(1:NGPTOT)=ZUVR(1:NGPTOT,1,1)
    ELSE
      LLCOP= .TRUE.
      CALL SPEUV(SPVOR,SPDIV,ZREDU,ZREEL,NFLSUR,1,1)
    ENDIF

  ! non-GFL thermodynamic variables:
  ELSEIF (ITYP <= (4+NFTHER)) THEN
    LLCOP= .TRUE.
    LLSPR= .TRUE.
    DO JSE=1,NSPEC2
      ZSPEC(JSE)= SPHV(ILEV,JSE,ITYP-4)
    ENDDO

  ! GFL variables:
  ! !!! not yet coded (transfer SPGFL into ZSPEC) !!!

  ! surface pressure:
  ELSEIF (IFLD == 1+(4+NFTHER)*NFLEVG) THEN
    !!! 4+NFTHER to be replaced by 4+NFTHER+YGFL%NUMSPFLDS !!!
    !!! when implementing the code for GFL variables       !!!
    LLCOP= .TRUE.
    LLSPR= .TRUE.
    DO JSE=1,NSPEC2
      ZSPEC(JSE)= SPSP(JSE)
    ENDDO
  ENDIF

  ! * 2.3 Inverse spectral transform

  IF (LLSPR) THEN
    IF (LELAM) THEN
      CALL ESPEREE(1,1,ZSPEC,ZREEL)
    ELSE
      CALL SPEREE(1,1,ZSPEC,ZREEL)
    ENDIF
  ENDIF

  ! from ln(Ps) to Ps, if required
  IF (IFLD == 1+(4+NFTHER)*NFLEVG .AND. LECHKPS) THEN
    !!! 4+NFTHER to be replaced by 4+NFTHER+YGFL%NUMSPFLDS !!!
    !!! when implementing the code for GFL variables       !!!
    DO J=1,NGPTOT
      ZREEL(J)= EXP(ZREEL(J))
    ENDDO
  ENDIF

  IF  (LLCOP) THEN

  ! * 2.4 Pick up gridpoint values

    DO J=1,IGPCHK
      IND= 2*NFLDCHK + (JF-1)*NGPCHK + J
      IF(LELAM) THEN
        INR= IXCHK(J)+NTSTAGP(IYCHK(J))-1
      ELSE
        INR= IXCHK(J)+NSTAGP(IYCHK(J))-1
      ENDIF
      ZDIAGL(IND)= ZREEL(INR)
    ENDDO

  ! * 2.5. Global tendency diagnostics
  !   (1/ ROOT-MEAN-SQUARE TENDENCY  2/ MEAN ABSOLUTE TENDENCY)

    IF (LECHKTND) THEN
      ZSUMR= 0.0_JPRB
      ZSUMA= 0.0_JPRB
      DO JGL=NDGSAL,NDGENL
        DO JLON=1,NONL(NPTRFLOFF+JGL,MY_REGION_EW)
          INZ= (JF-1)*(NDGENL-NDGSAL+1)*NDLON + (JGL-1)*NDLON + JLON
          IF(LELAM) THEN
            INR= JLON+NTSTAGP(JGL)-1
          ELSE  
            INR= JLON+NSTAGP(JGL)-1
          ENDIF
          IF (KSTEP > NSTAR2) THEN
            ZSUMR= ZSUMR +    (ZREEL(INR)-TENDCHK(INZ))**2
            ZSUMA= ZSUMA + ABS(ZREEL(INR)-TENDCHK(INZ))
          ENDIF
          TENDCHK(INZ)= ZREEL(INR)
        ENDDO
      ENDDO
      IND= 2*JF-1
      ZDIAGL(IND  )= ZSUMR
      ZDIAGL(IND+1)= ZSUMA
    ENDIF

  ENDIF

ENDDO

!     ------------------------------------------------------------------

!           3. Communication between processors.
!              ---------------------------------

IGPCUM= 0
IF (MYPROC /= 1) THEN
  ! Sending information (on all fields)
  ITAGS= MTAGDISTGP + (KSTEP+1)*NPROC + MYPROC
  IERR= 0
  CALL MPL_SEND(ZDIAGL,KDEST=NPRCIDS(1),KTAG=ITAGS, &
   & CDSTRING='ECHKEVO:')  
ELSE
  ! Gathering information (on all fields)
  DO JF=1,NFLDCHK
    DO J=1,IGPCHK
      IND= 2*NFLDCHK + (JF-1)*NGPCHK + J
      ZDIAG(IND)=ZDIAGL(IND)
    ENDDO
    IND=2*JF-1
    ZDIAG(IND  )= ZDIAG(IND  )+ZDIAGL(IND  )
    ZDIAG(IND+1)= ZDIAG(IND+1)+ZDIAGL(IND+1)
  ENDDO
  IGPCUM= IGPCHK
  DO JPROC=1,NPRGPNS
    LLDONE= .FALSE.
    DO WHILE (.NOT. LLDONE .AND. JPROC /= 1)
      ITAGS= MTAGDISTGP+ (KSTEP+1)*NPROC + JPROC
      IERR= 0
      LLWAIT= .FALSE.
      LLEXIST= .FALSE.
      CALL MPL_PROBE(KSOURCE=JPROC,KTAG=ITAGS,LDWAIT=LLWAIT, &
       & LDFLAG=LLEXIST,CDSTRING='ECHKEVO:')  
      IF (LLEXIST) THEN
        LLDONE=.TRUE.
        IERR= 0
        ILENR= 0
        ISNDR= 0
        ITAGR= 0
        ILLPCHK=NLENCHK+1
        CALL MPL_RECV(ZDIAGL(1:ILLPCHK),KSOURCE=NPRCIDS(JPROC),KTAG=ITAGS, &
         & KOUNT=ILENR,CDSTRING='ECHKEVO:')  
        IF (ILENR /= (NLENCHK+1))CALL ABOR1('ECHKEVO/DM : LENGTH ERROR')
        IGPLOC= NINT(ZDIAGL(NLENCHK+1))
        DO JF=1,NFLDCHK
          DO J=1,IGPLOC
            IND= 2*NFLDCHK +(JF-1)*NGPCHK + J
            ZDIAG(IND+IGPCUM)= ZDIAGL(IND)
          ENDDO
          IND=2*JF-1
          ZDIAG(IND  )= ZDIAG(IND  ) + ZDIAGL(IND  )
          ZDIAG(IND+1)= ZDIAG(IND+1) + ZDIAGL(IND+1)
        ENDDO
        IGPCUM= IGPCUM+IGPLOC
      ELSE
        LLDONE= .FALSE.
      ENDIF
    ENDDO
  ENDDO
  IF (IGPCUM /= NGPCHK) CALL ABOR1('ECHKEVO/DM : POINTS LOST')
  DO JF=1,2*NFLDCHK,2
    ZDIAG(JF  )= SQRT(ZDIAG(JF)/REAL(NGPTOTG,JPRB))
    ZDIAG(JF+1)= ZDIAG(JF+1)/REAL(NGPTOTG,JPRB)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!           4. Write out for diagnostics
!              -------------------------

IF (MYPROC == 1) THEN

  WRITE(CLNSTEP,'(I4)') KSTEP
  CLNOMA='RE'//CLNSTEP//'0000000000'
  CALL FAISAN(IREP,NULUSR3,CLNOMA,ZDIAG,NLENCHK)
  IF (KSTEP == NSTOP) CALL FAIRME(IREP,NULUSR3,'UNKNOWN')

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECHKEVO',1,ZHOOK_HANDLE)
END SUBROUTINE ECHKEVO
