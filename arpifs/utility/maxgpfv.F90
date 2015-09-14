SUBROUTINE MAXGPFV(YDGEOMETRY,PFLD,PMAX)

!**** *MAXGPFV*  - COMPUTE MAXIMUM VALUE OF A GRIDPOINT FIELD

!     PURPOSE.
!     --------
!        COMPUTE MAXIMUM VALUE.

!**   INTERFACE.
!     ----------
!       *CALL* *MAXGPFV*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         PFLD    : FIELD 

!        OUTPUT:
!         PMAX    : MAXIMUM VALUE OF FIELD

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      R. El Khatib & J-F Estrade : 04-08-03 No comminication if 1 proc only.
!      M.Hamrud      01-Jul-2006  Revised surface fields
!      K.Yessad (Oct 2009) Use DIWRGRID for DM communications.
!      R. El Khatib : 23-Apr-2010 use diwgrid_mod instead of diwgrid
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NPROC, LMPOFF, NPRCIDS, MY_REGION_NS, MY_REGION_EW, NGPSET2PE,&
 & N_REGIONS, N_REGIONS_NS 
USE YOMTAG   , ONLY : MTAGDISTGP
USE DIWRGRID_MOD,ONLY : DIWRGRID_SEND, DIWRGRID_RECV
USE MPL_MODULE, ONLY : MPL_BARRIER, MPL_SEND, MPL_RECV

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFLD(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMAX 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZREALG(YDGEOMETRY%YRGEM%NGPTOTG)
REAL(KIND=JPRB) :: ZMAX(1)
REAL(KIND=JPRB) :: ZREALL(YDGEOMETRY%YRGEM%NGPTOT)

INTEGER(KIND=JPIM) :: IEND, IGL1, IGL2, ILEN, ILRECV,&
 & IBL, IPROC1, IPROCA1, IPROCB1, IRCV,&
 & ISND, IST, ITAG, JA,&
 & JB, JGL, JKGLO, JLON, JROF  

LOGICAL :: LLPROC1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MAXGPFV',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGLG=>YDDIM%NDGLG, NDGUNG=>YDDIM%NDGUNG, NDGUXG=>YDDIM%NDGUXG, &
 & NDLUNG=>YDDIM%NDLUNG, NDLUXG=>YDDIM%NDLUXG, NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG, NLOENG=>YDGEM%NLOENG)
!     ------------------------------------------------------------------

!*    1.  EXTRACT FIELD AND COMPUTE MAXIMUM VALUE
!         ---------------------------------------

! * Define "main" processor IPROC1.

IPROCA1=1
IPROCB1=1
IPROC1=NGPSET2PE(IPROCA1,IPROCB1)
LLPROC1=(MY_REGION_NS == IPROCA1).AND.(MY_REGION_EW == IPROCB1)


! * Fetch DM-local data ZREALL in GPPBUF.

  DO JKGLO=1,NGPTOT,NPROMA

    IST=1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA + 1
    
    DO JROF=IST,IEND
      ZREALL(JROF+JKGLO-1)=PFLD(JROF,IBL)
    ENDDO

  ENDDO

! * Communicate DM-local data ZREALL to the DM-global array 
!   ZREALG in the "main" processor IPROC1.

  IF( NPROC > 1 )THEN
    IF (.NOT.LLPROC1) THEN
      CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,IPROC1,1,ZREALL,1)
    ELSE
      CALL DIWRGRID_RECV(YDGEOMETRY,1,ZREALL,1,ZREALG)
    ENDIF
    CALL MPL_BARRIER(CDSTRING='MAXGPFV:')
  ELSE
    ZREALG(1:NGPTOTG)=ZREALL(1:NGPTOT)
  ENDIF

! First and last rows in ZREALG: 
  IGL1=1
  IGL2=NDGLG

  IF (LLPROC1) THEN

!   * Computes the maximum PMAX of field ZREALG in the "main" processor
!     IPROC1 and prints it.

    ILEN=0
    PMAX=ZREALG(ILEN+MAX(NDLUNG,1))

    DO JGL=MAX(NDGUNG,IGL1),MIN(NDGUXG,IGL2)
      DO JLON=MAX(NDLUNG,1),MIN(NDLUXG,NLOENG(JGL))
        PMAX=MAX(PMAX,ZREALG(ILEN+JLON))
      ENDDO
      ILEN=ILEN+NLOENG(JGL)
    ENDDO

    WRITE (NULOUT,*) ' MAXGPFV : MAX. VALUE = ', PMAX

  ENDIF

! * Communicates PMAX to all other processors if DM.

  IF (.NOT.LMPOFF .AND. NPROC > 1) THEN

!   send PMAX 

    IF( LLPROC1 )THEN
      DO JA=1,N_REGIONS_NS
        DO JB=1,N_REGIONS(JA)
          ISND=NGPSET2PE(JA,JB)
          ITAG=MTAGDISTGP
          ZMAX(1)=PMAX
          CALL MPL_SEND(ZMAX,KDEST=NPRCIDS(ISND),KTAG=ITAG,&
           & CDSTRING='MAXGPFV:')  
        ENDDO
      ENDDO
    ENDIF

!   receive PMAX

    ILEN=1
    IRCV=1
    ITAG=MTAGDISTGP
    CALL MPL_RECV(ZMAX,KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,&
     & KOUNT=ILRECV,CDSTRING='MAXGPFV:')  
    IF (ILRECV /= ILEN ) THEN
      CALL ABOR1(' MAXGPFV:ERROR IN MPL_RECV')
    ENDIF

    CALL MPL_BARRIER(CDSTRING='MAXGPFV:')

  ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('MAXGPFV',1,ZHOOK_HANDLE)
END SUBROUTINE MAXGPFV
