SUBROUTINE LAIDDI_INIT(YDSLREP,KPROMA,KPROMB,KSTART,KPROF,KFLEV,KL0,&
 & KMAP,PSIGN )  

!**** *LAIDDI_INIT - semi-LAgrangian scheme:   (adjoint version)
!                 Initialise for BI-dimensional 12 points interpolations.

!     Purpose.
!     --------
!       Initialise for bi-dimensional 12 point interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIDDI_INIT(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KL0
!                      ,KMAP,PSIGN)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point
!                    quantities.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!        OUTPUT:
!          KMAP    - mapping array for bit reproducibility
!          PSIGN   - sign (+ or -) to be applied to point (symmetric/
!                    antisymmetric properties at polar latitudes)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        G. Mozdzynski (ECMWF)

!     Modifications.
!     --------------
!      Original : 00/08/16
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Sep 2008): update comments + cleanings.
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

! arp/ifs dependencies to be solved later.
USE YOMSLREP , ONLY : TSLREP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSLREP)      ,INTENT(INOUT) :: YDSLREP
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KMAP(KPROMB,12,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSIGN(KPROMB,12,KFLEV,2) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF
INTEGER(KIND=JPIM) :: I1,I2,I3,I4,I5,I6,I7,I8,I9,I10,I11,I12
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDDI_INIT',0,ZHOOK_HANDLE)
ASSOCIATE(NADMAP=>YDSLREP%NADMAP, RSASIGN=>YDSLREP%RSASIGN)
!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

DO JLEV=1,KFLEV

!OCL NOVREC
  DO JROF=KSTART,KPROF

    I1=KL0(JROF,JLEV,0)+1
    I2=KL0(JROF,JLEV,0)+2
    I3=KL0(JROF,JLEV,1)
    I4=KL0(JROF,JLEV,1)+1
    I5=KL0(JROF,JLEV,1)+2
    I6=KL0(JROF,JLEV,1)+3
    I7=KL0(JROF,JLEV,2)
    I8=KL0(JROF,JLEV,2)+1
    I9=KL0(JROF,JLEV,2)+2
    I10=KL0(JROF,JLEV,2)+3
    I11=KL0(JROF,JLEV,3)+1
    I12=KL0(JROF,JLEV,3)+2

    KMAP(JROF,1,JLEV)=NADMAP(I1)
    KMAP(JROF,2,JLEV)=NADMAP(I2)
    KMAP(JROF,3,JLEV)=NADMAP(I3)
    KMAP(JROF,4,JLEV)=NADMAP(I4)
    KMAP(JROF,5,JLEV)=NADMAP(I5)
    KMAP(JROF,6,JLEV)=NADMAP(I6)
    KMAP(JROF,7,JLEV)=NADMAP(I7)
    KMAP(JROF,8,JLEV)=NADMAP(I8)
    KMAP(JROF,9,JLEV)=NADMAP(I9)
    KMAP(JROF,10,JLEV)=NADMAP(I10)
    KMAP(JROF,11,JLEV)=NADMAP(I11)
    KMAP(JROF,12,JLEV)=NADMAP(I12)

    PSIGN(JROF,1,JLEV,1)=RSASIGN(MOD(I1-1,KPROMA)+1,1)
    PSIGN(JROF,1,JLEV,2)=RSASIGN(MOD(I1-1,KPROMA)+1,2)
    PSIGN(JROF,2,JLEV,1)=RSASIGN(MOD(I2-1,KPROMA)+1,1)
    PSIGN(JROF,2,JLEV,2)=RSASIGN(MOD(I2-1,KPROMA)+1,2)
    PSIGN(JROF,3,JLEV,1)=RSASIGN(MOD(I3-1,KPROMA)+1,1)
    PSIGN(JROF,3,JLEV,2)=RSASIGN(MOD(I3-1,KPROMA)+1,2)
    PSIGN(JROF,4,JLEV,1)=RSASIGN(MOD(I4-1,KPROMA)+1,1)
    PSIGN(JROF,4,JLEV,2)=RSASIGN(MOD(I4-1,KPROMA)+1,2)
    PSIGN(JROF,5,JLEV,1)=RSASIGN(MOD(I5-1,KPROMA)+1,1)
    PSIGN(JROF,5,JLEV,2)=RSASIGN(MOD(I5-1,KPROMA)+1,2)
    PSIGN(JROF,6,JLEV,1)=RSASIGN(MOD(I6-1,KPROMA)+1,1)
    PSIGN(JROF,6,JLEV,2)=RSASIGN(MOD(I6-1,KPROMA)+1,2)
    PSIGN(JROF,7,JLEV,1)=RSASIGN(MOD(I7-1,KPROMA)+1,1)
    PSIGN(JROF,7,JLEV,2)=RSASIGN(MOD(I7-1,KPROMA)+1,2)
    PSIGN(JROF,8,JLEV,1)=RSASIGN(MOD(I8-1,KPROMA)+1,1)
    PSIGN(JROF,8,JLEV,2)=RSASIGN(MOD(I8-1,KPROMA)+1,2)
    PSIGN(JROF,9,JLEV,1)=RSASIGN(MOD(I9-1,KPROMA)+1,1)
    PSIGN(JROF,9,JLEV,2)=RSASIGN(MOD(I9-1,KPROMA)+1,2)
    PSIGN(JROF,10,JLEV,1)=RSASIGN(MOD(I10-1,KPROMA)+1,1)
    PSIGN(JROF,10,JLEV,2)=RSASIGN(MOD(I10-1,KPROMA)+1,2)
    PSIGN(JROF,11,JLEV,1)=RSASIGN(MOD(I11-1,KPROMA)+1,1)
    PSIGN(JROF,11,JLEV,2)=RSASIGN(MOD(I11-1,KPROMA)+1,2)
    PSIGN(JROF,12,JLEV,1)=RSASIGN(MOD(I12-1,KPROMA)+1,1)
    PSIGN(JROF,12,JLEV,2)=RSASIGN(MOD(I12-1,KPROMA)+1,2)

  ENDDO

ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LAIDDI_INIT',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDDI_INIT
