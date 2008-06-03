SUBROUTINE EJGNRGGAD(KNUMB,KSTGLO,PVARGP,&
 & PVORT0,PDIVT0,PTT0,PQT0,PSPT0,&
 & PT5,PGFL5,PSP5)

!**** *EJGNRGGAD* - adj. of normalization of increments by the gridpoint stdev

!     PURPOSE.
!     --------

!     Change of variable from the (un)balanced model variables to 
!     control variables in gridpoint space, including
!     multiplication by gridpoint forecast error standard deviations
!     and gridpoint change of nonlinear humidity variable.

!     Optionally, normalize the analysis increments in gridpoint space throughout
!     the C+I+E zones to get rid of biperiodic structures that can affect the
!     opposite side of the limited area after FFT.

!**   INTERFACE.
!     ----------
!        *CALL* *EJGNRGGAD(...)

!        EXPLICIT ARGUMENTS :
!        --------------------
!        KNUMB     : last  point of computations               (input)
!        KSTGLO    : global offset                             (input)
!        PVARGP    : weights for the projection                (input)
!        PVORT0    : vorticity time t                          (input/output)
!        PDIVT0    : divergence time t                         (input/output)
!        PTT0      : temperature time t                        (input/output)
!        PQT0      : specifc humidity time t                   (input/output)
!        PSPT0     : surface pressure variable time t          (input/output)
!        PT5       : trajectory temperature                    (input)
!        PGFL5     : trajectory GFL                            (input) 
!        PSP5      : trajectory surface pressure               (input)

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!     We normalize the analysis increments in gridpoint space using ZFCE array,
!     which contains horizontally varying standard deviations of forecast errors
!     (or mean spectral values, in case that gridpoint values are not available).
!     We also perform a grid point change of humidity variable in case of nonlinear
!     humidity Jb formulation.
!     In case of LEVARGP=.TRUE. we project the analysis increments in gridpoint
!     space throughout the C+I+E zones, with the gridpoint projector close to 1
!     in the interior and smoothly decreasing to 0 through the coupling
!     and extension areas (beware, it is 1-gvargp !!).

!     EXTERNALS.
!     ----------

!          SC2RDG  - read in gridpoind array from work file
!          GPPREH  - compute half level pressure
!          GPXYB   - computes auxillary arrays related to the hybrid coordinate
!          GPPREF  - compute full level pressure
!          QNEGLIM - limits specific humidity to positive values
!          GPRH    - computes Es and RH from T and q

!     REFERENCE.
!     ----------

!          NONE

!     AUTHOR.
!     -------
!        Claude Fischer  *Meteo-France/GMAP*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2000-01-10
!        C. Fischer:01-03-14 remove lmessp
!        A.Bogatchev: 03-10-06 remove LNOQ
!        M.Hamrud:      01-Oct-2003 CY28 Cleaning
!        B. Chapnik: 09-Mar-2006 phasing w/ CY30R2
!        A.Bogatchev : 25-Oct-2007 removing of severe breaks of coding rools
!        R. El Ouaraini & L. Berre: 07-07-2007 Introduction of the new humidity control variable
!        B.Strajnar & L. Berre: 06-02-2008 Normalization using horizontal maps of forecast errors
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMGRB   , ONLY : NGRBVO, NGRBD, NGRBT, NGRBQ,  NGRBLNSP
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMGEM   , ONLY : VBH   ,VAH   ,VC   ,VDELB
USE YEMVARGP , ONLY : LEVARGP
USE YOMCST   , ONLY : RV   ,RCPV   ,RETV   ,RCW,&
 & RCS   ,RLVTT   ,RLSTT   ,RTT   ,RALPW   ,&
 & RBETW   ,RGAMW   ,RALPS   ,RBETS   ,RGAMS   ,&
 & RALPD   ,RBETD   ,RGAMD   ,RD   ,RG   ,RKAPPA
USE YOMJG    , ONLY : LJB_NONLINEAR_CVHUM, &
                    & SPJB_VARS_INFO, N_SPJB_VARS, NOFCEF
USE YOMCVA  , ONLY  : NVA3D
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES ,&
 & R5LES    ,R5IES   ,R5ALVCP  ,R5ALSCP  ,RALVDCP  ,RALSDCP ,&
 & RTWAT    ,RTICE   ,RTICECU  ,RTWAT_RTICE_R, RTWAT_RTICECU_R
USE YOMFCEB  , ONLY : FCEBUF
USE YOM_YGFL , ONLY : YGFL,  YQ
USE YOMJBCHVAR , ONLY : RQT   ,RHMIN   ,RHSTD   ,O3MIN   ,O3STD

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVARGP(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL5(NPROMA,NFLEVG,YGFL%NDIM5)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP5(NPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVORT0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIVT0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQT0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0(NPROMA)
REAL(KIND=JPRB), ALLOCATABLE :: ZGP3JB(:,:,:)
REAL(KIND=JPRB) :: ZPRE5 (NPROMA,0:NFLEVG  ),ZPRE5F (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDELP5(NPROMA,0:NFLEVG+1),ZRDELP5(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLNPR5(NPROMA,  NFLEVG  ),ZALPH5 (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRTGR5(NPROMA,  NFLEVG  )
REAL(KIND=JPRB) :: ZRPRE5(NPROMA,  NFLEVG  ),ZRPP5  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZES5  (NPROMA,  NFLEVG  ),ZRH5   (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZQTBAL(NPROMA), ZQSIGMA(NPROMA)
REAL(KIND=JPRB) :: ZQ5(NPROMA,NFLEVG)
!     DUMMY LOGICAL
LOGICAL            :: LL_Q 
!     REAL DUMMY ARRAYS
REAL(KIND=JPRB) :: ZFCE(NPROMA,NOFCEF)
INTEGER(KIND=JPIM) :: JL, JLEV, JROF, JFIELD
INTEGER(KIND=JPIM) :: IPTJBVO, IPTJBD, IPTJB, IPTJB_T,&
                    & IPTJBTU, IPTJBQ, IPTJBPSU,&
                    & ISTC, IENDC, IPCT,&
                    & IOFFVO, IOFFD, IOFFTU, IOFFQ, IOFFPSU,&
                    & ILEVM2, IST, IEND
INTEGER(KIND=JPIM) :: ILTROP(NPROMA)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE, ZSTAB


#include "abor1.intfb.h"
#include "sc2rdg.intfb.h"
#include "fcttre.h"
#include "fcttrm.h"
#include "fjbchvar.h"
#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gprh.intfb.h"
#include "gpxyb.intfb.h"
#include "qneglim.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EJGNRGGAD',0,ZHOOK_HANDLE)
IST=1
IEND  = KNUMB
ISTC  = 1
IENDC = KNUMB

IPCT = 1
CALL SC2RDG (FCEBUF,IPCT,KSTGLO,ISTC,IENDC,ZFCE)

!     Where are the fields I want in FCE arrays ?
!     ------------------------------------------
LL_Q=.FALSE.
  DO JFIELD=1,N_SPJB_VARS
    IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBVO) THEN
      IPTJBVO = SPJB_VARS_INFO(JFIELD)%IPTJB
      IOFFVO = SPJB_VARS_INFO(JFIELD)%IPTFCE-1
    ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBD) THEN
      IPTJBD  = SPJB_VARS_INFO(JFIELD)%IPTJB
      IOFFD = SPJB_VARS_INFO(JFIELD)%IPTFCE-1
    ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
      IPTJBTU = SPJB_VARS_INFO(JFIELD)%IPTJB
      IOFFTU = SPJB_VARS_INFO(JFIELD)%IPTFCE-1
    ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
      IPTJBQ  = SPJB_VARS_INFO(JFIELD)%IPTJB
      IOFFQ = SPJB_VARS_INFO(JFIELD)%IPTFCE-1
      LL_Q=.TRUE.
    ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
      IPTJBPSU= SPJB_VARS_INFO(JFIELD)%IPTJB
      IOFFPSU = SPJB_VARS_INFO(JFIELD)%IPTFCE-1
    ELSE
      WRITE (NULOUT,*) 'DON''T KNOW WHAT TO DO WITH GRIB CODE ', &
                      & SPJB_VARS_INFO(JFIELD)%IGRIBCODE
     CALL ABOR1('UNEXPECTED  GRIBCODE')
    ENDIF
  ENDDO


!     -----------------------------------------------------------------

!    *  2. Normalization by standard deviation of background error

!*     a. Normalize and project input perturbations
!      ------------------------------

IF (.NOT. LEVARGP)  THEN
  DO JROF=IST,IEND
    PSPT0(JROF)=PSPT0(JROF)/ZFCE(JROF,1+IOFFPSU)
  ENDDO
  DO JLEV=1,NFLEVG
    DO JL=IST,IEND
      PVORT0(JL,JLEV)=PVORT0(JL,JLEV)/ZFCE(JL,JLEV+IOFFVO)
      PDIVT0(JL,JLEV)=PDIVT0(JL,JLEV)/ZFCE(JL,JLEV+IOFFD)
      PTT0(JL,JLEV)=PTT0(JL,JLEV)/ZFCE(JL,JLEV+IOFFTU)
      IF (.NOT. LJB_NONLINEAR_CVHUM)  THEN
        PQT0(JL,JLEV)=PQT0(JL,JLEV)/ZFCE(JL,JLEV+IOFFQ)
      ENDIF
    ENDDO
  ENDDO
ELSE
  DO JROF=IST,IEND
    PSPT0(JROF)=PSPT0(JROF)/(ZFCE(JROF,1+IOFFPSU)*(1.0_JPRB-PVARGP(JROF)))
  ENDDO
  DO JLEV=1,NFLEVG
    DO JL=IST,IEND
      PVORT0(JL,JLEV)=PVORT0(JL,JLEV)/(ZFCE(JL,JLEV+IOFFVO)*(1.0_JPRB-PVARGP(JL)))
      PDIVT0(JL,JLEV)=PDIVT0(JL,JLEV)/(ZFCE(JL,JLEV+IOFFD)*(1.0_JPRB-PVARGP(JL)))
      PTT0(JL,JLEV)=PTT0(JL,JLEV)/(ZFCE(JL,JLEV+IOFFTU)*(1.0_JPRB-PVARGP(JL)))
      IF (.NOT. LJB_NONLINEAR_CVHUM) THEN
        PQT0(JL,JLEV)=PQT0(JL,JLEV)/(ZFCE(JL,JLEV+IOFFQ)*(1.0_JPRB-PVARGP(JL)))
      ENDIF
    ENDDO
  ENDDO
ENDIF

!     *    1.   TRAJECTORY CALCULATIONS FOR CHANGE OF VARIABLE
!*              Humidity (RH'/sigma(RH_b) --> q')

IF (LJB_NONLINEAR_CVHUM .AND. &
  & ANY(SPJB_VARS_INFO(:)%IGRIBCODE==NGRBQ)) THEN

!*         a. Compute pressure at full levels

  DO JROF=IST,IEND
    ZPRE5(JROF,NFLEVG)=EXP(PSP5(JROF))
  ENDDO

  CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE5)
  CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC,&
   & ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,&
   & ZRPRE5,ZRPP5)
  CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH5,ZPRE5,ZPRE5F)

!*         b. Compute relative humidity

  ZQ5(:,:)=PGFL5(:,:,YQ%MP5)
  CALL QNEGLIM (ZQ5,1,NPROMA,1,NFLEVG,IST,IEND,1,NFLEVG)
  CALL GPRH(.FALSE.,NPROMA,IST,IEND,NFLEVG,1.0_JPRB,0.0_JPRB,&
   & ZQ5,PT5,ZPRE5F,ZES5,ZRH5)

!*        c. Compute tropopause height from lapse rate definition

  ILEVM2=NFLEVG-2
  DO JROF=IST,IEND
    ILTROP(JROF)=ILEVM2
  ENDDO

  DO JLEV=1,ILEVM2
    DO JROF=IST,IEND
      IF (ZPRE5F(JROF,JLEV) >= 7.E3_JPRB .AND.&
         & ZPRE5F(JROF,JLEV) <= 5.E4_JPRB) THEN
        ZSTAB=ZPRE5F(JROF,JLEV+1)*(PT5(JROF,JLEV+2)-PT5(JROF,JLEV))/&
         & (PT5(JROF,JLEV+1)*(ZPRE5F(JROF,JLEV+2)-ZPRE5F(JROF,JLEV)))+&
         & RD*PT5(JROF,JLEV+1)*2.5E-4_JPRB/(RG*RG)
        IF (ILTROP(JROF) == ILEVM2 .AND. ZSTAB > RKAPPA) THEN
          ILTROP(JROF)=JLEV
        ENDIF
      ELSEIF (ZPRE5F(JROF,JLEV) > 5.E4_JPRB .AND. ILTROP(JROF) == ILEVM2)THEN
        ILTROP(JROF)=JLEV-1
      ENDIF
    ENDDO
  ENDDO
ENDIF

!*         1.2  Adjoint of variable transforms for nonlinear humidity, etc.

IF (LJB_NONLINEAR_CVHUM) THEN

  IPTJB_T=HUGE(IPTJB_T)
  DO JFIELD=1,N_SPJB_VARS
    IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
      IPTJB_T=SPJB_VARS_INFO(JFIELD)%IPTJB
    ENDIF
  ENDDO

  IF (IPTJB_T==HUGE(IPTJB_T)) THEN
    CALL ABOR1 ('LJB_NONLINEAR_CVHUM REQUIRES TEMPERATURE IN Jb')
  ENDIF

  ALLOCATE (ZGP3JB(NPROMA,NFLEVG,NVA3D))

  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      ZGP3JB(JROF,JLEV,IPTJB_T) = 0.0_JPRB
      ZGP3JB(JROF,JLEV,IPTJBQ)  = 0.0_JPRB
    ENDDO
  ENDDO

  DO JFIELD=1,N_SPJB_VARS
    IPTJB=SPJB_VARS_INFO(JFIELD)%IPTJB

!* Relative humidity transform

    IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          ZQSIGMA(JROF)=FQSIGMA(JLEV,ZRH5(JROF,JLEV))
          ZQTBAL(JROF)=1.0_JPRB
          IF (JLEV <= ILTROP(JROF)) THEN
            ZQTBAL(JROF)=0.0_JPRB
            ZQSIGMA(JROF)=0.000000001_JPRB*ZQSIGMA(JROF)
          ELSEIF (JLEV == ILTROP(JROF)+1) THEN
            ZQTBAL(JROF)=0.1_JPRB
            ZQSIGMA(JROF)=0.1_JPRB*ZQSIGMA(JROF)
          ELSEIF (JLEV == ILTROP(JROF)+2) THEN
            ZQTBAL(JROF)=0.2_JPRB
            ZQSIGMA(JROF)=0.2_JPRB*ZQSIGMA(JROF)
          ELSEIF (JLEV == ILTROP(JROF)+3) THEN
            ZQTBAL(JROF)=0.5_JPRB
            ZQSIGMA(JROF)=0.5_JPRB*ZQSIGMA(JROF)
          ELSEIF (JLEV == ILTROP(JROF)+4) THEN
            ZQTBAL(JROF)=0.8_JPRB
            ZQSIGMA(JROF)=0.8_JPRB*ZQSIGMA(JROF)
          ELSEIF (JLEV == ILTROP(JROF)+5) THEN
            ZQTBAL(JROF)=0.9_JPRB
            ZQSIGMA(JROF)=0.9_JPRB*ZQSIGMA(JROF)
          ENDIF
        ENDDO

 !* The normalized temperature and humidity are used here

        DO JROF=IST,IEND
          ZGP3JB(JROF,JLEV,IPTJB_T) = PTT0(JROF,JLEV)
          ZGP3JB(JROF,JLEV,IPTJB)   = PQT0(JROF,JLEV)
          ZGP3JB(JROF,JLEV,IPTJB_T) = ZGP3JB(JROF,JLEV,IPTJB_T)&
           & -ZGP3JB(JROF,JLEV,IPTJB)*ZRH5(JROF,JLEV)&
           & *ZQTBAL(JROF)*FOETB(PT5(JROF,JLEV)) &
           & /ZQSIGMA(JROF)
          ZGP3JB(JROF,JLEV,IPTJB) = ZGP3JB(JROF,JLEV,IPTJB)&
           & *(ZRH5(JROF,JLEV)/ZQ5(JROF,JLEV))&
           & /ZQSIGMA(JROF)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

  IF(LJB_NONLINEAR_CVHUM) THEN
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PQT0(JROF,JLEV) = ZGP3JB(JROF,JLEV,IPTJBQ)
        PTT0(JROF,JLEV) = ZGP3JB(JROF,JLEV,IPTJB_T)
      ENDDO
    ENDDO
  ENDIF

  DEALLOCATE (ZGP3JB)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EJGNRGGAD',1,ZHOOK_HANDLE)
END SUBROUTINE EJGNRGGAD
