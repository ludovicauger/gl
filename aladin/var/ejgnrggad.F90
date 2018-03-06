SUBROUTINE EJGNRGGAD(YDGEOMETRY,KNUMB,KSTGLO,PVARGP,&
 & PVORT0,PDIVT0,PTT0,PQT0,PSPT0,YD_JB_STRUCT) 

!**** *EJGNRGGAD* - adj. of normalization of increments by the gridpoint stdev

!     PURPOSE.
!     --------

!     Change of variable from the (un)balanced model variables to 
!     control variables in gridpoint space, including
!     multiplication by gridpoint forecast error standard deviations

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

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!     We normalize the analysis increments in gridpoint space using ZFCE array,
!     which contains horizontally varying standard deviations of forecast errors
!     (or mean spectral values, in case that gridpoint values are not available).
!     In case of LEVARGP=.TRUE. we project the analysis increments in gridpoint
!     space throughout the C+I+E zones, with the gridpoint projector close to 1
!     in the interior and smoothly decreasing to 0 through the coupling
!     and extension areas (beware, it is 1-gvargp !!).

!     EXTERNALS.
!     ----------

!          SC2RDG  - read in gridpoind array from work file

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
!        A.Bogatchev : 09-05-26 CY36 cleaning
!        T. Montmerle (May 2011) : oopsimization
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        A. Ambar, Feb-2018: CY46, Coherence with modified modules (FCE%BUF), YOMGRIB replaced by YOM_GRIB_CODES
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOM_GRIB_CODES  , ONLY : NGRBVO, NGRBD, NGRBT, NGRBQ,  NGRBLNSP
USE YEMVARGP , ONLY : LEVARGP
USE YOMJG , ONLY : TYPE_JB_STRUCT
                                 ! YD_JB_STRUCT%SPJB_VARS_INFO, N_SPJB_VARS, NOFCEF

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVARGP(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVORT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIVT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT0(YDGEOMETRY%YRDIM%NPROMA)
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT

!     ------------------------------------------------------------------

LOGICAL            :: LL_Q 
REAL(KIND=JPRB) :: ZFCE(YDGEOMETRY%YRDIM%NPROMA,YD_JB_STRUCT%JB_DATA%NOFCEF)
INTEGER(KIND=JPIM) :: JL, JLEV, JROF, JFIELD
INTEGER(KIND=JPIM) :: IPTJBVO, IPTJBD, IPTJB,&
                    & IPTJBTU, IPTJBQ, IPTJBPSU,&
                    & ISTC, IENDC,&
                    & IOFFVO, IOFFD, IOFFTU, IOFFQ, IOFFPSU,&
                    & IST, IEND
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EJGNRGGAD',0,ZHOOK_HANDLE)

ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA, NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG )
!     ------------------------------------------------------------------

IST=1
IEND  = KNUMB
ISTC  = 1
IENDC = KNUMB

ZFCE = YD_JB_STRUCT%JB_DATA%FCE%BUF (:, :, 1+(KSTGLO-1)/YDGEOMETRY%YRDIM%NPROMA)

!     Where are the fields I want in FCE arrays ?
!     ------------------------------------------
LL_Q=.FALSE.
DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBVO) THEN
    IPTJBVO = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    IOFFVO = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE-1
  ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBD) THEN
    IPTJBD  = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    IOFFD = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE-1
  ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
    IPTJBTU = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    IOFFTU = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE-1
  ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
    IPTJBQ  = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    IOFFQ = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE-1
    LL_Q=.TRUE.
  ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
    IPTJBPSU= YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    IOFFPSU = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE-1
  ELSE
    WRITE (NULOUT,*) 'DON''T KNOW WHAT TO DO WITH GRIB CODE ',&
                    & YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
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
      IF (.NOT. YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM)  THEN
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
      IF (.NOT. YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM) THEN
        PQT0(JL,JLEV)=PQT0(JL,JLEV)/(ZFCE(JL,JLEV+IOFFQ)*(1.0_JPRB-PVARGP(JL)))
      ENDIF
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EJGNRGGAD',1,ZHOOK_HANDLE)
END SUBROUTINE EJGNRGGAD

