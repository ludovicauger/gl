SUBROUTINE EPAK3W(KLON,KFLEV,KDIMCPL_GMV,KDIMCPL_GMVS,KDIMCPL_GFL,&
 & KDD01,KEFRCL,KSTEP,KSTOP,LDQCPL,LDCCPL,LDTENC,LDALLTC,&
 & PGT3GMV,PGT3GMVS,PGT3GFL,PGMVCPL,PGMVSCPL,PGFLCPL)

!**** EPAK3W
!     ------

!     Purpose :
!     -------
!       Tranferring one packet of the gridpoint state variables to PGMVCPL,PGMVSCPL,PGFLCPL
!       holding the E+I area only.

!**   Interface :
!     ----------
!       *CALL* *EPAK3W(....)

!     Explicit arguments :
!     -------------------

!      INPUT:
!        KLON         : horizontal dimension of grid-point arrays.
!        KFLEV        : number of levels.
!        KDIMCPL_GMV  : number of coupled GMV fields.
!        KDIMCPL_GMVS : number of coupled GMVS fields.
!        KDIMCPL_GFL  : number of coupled GFL fields.
!        KDD01        : indication of proper part of buffers PG..CPL for writing of LBC.
!        KEFRCL       : frequency of updating the lateral boundary coupling fields.
!                       The LBC fields will be updated every KEFRCL time steps.
!        KSTEP        : The timestep of the coupling procedure 
!        KSTOP        : Total number of timestep
!        LDQCPL       : if T (resp. F), quadratic (resp. linear) temporal interpolation.
!        LDCCPL       : if T (resp. F), cubic (resp. linear) temporal interpolation.
!        LDTENC       : T if tendency coupling of surface pressure is switched on.
!        LDALLTC      : relevant when LDTENC=T and linear temporal interpolation.
!                       T: tendency coupling of surf. pres. at every step.
!                       F: tend. coupl., except at every KEFRCL time steps.
!        PGT3GMV      : input GMV coupler.
!        PGT3GMVS     : input GMVS coupler.
!        PGT3GFL      : input GFL coupler.

!      INOUT:
!        PGMVCPL      : GMV coupler at instants where couplers are read on files.
!        PGMVSCPL     : GMVS coupler at instants where couplers are read on files.
!        PGFLCPL      : GFL coupler at instants where couplers are read on files.

!     Implicit arguments :
!     -------------------

!     Method.
!     ------
!      Complete latitude by latitude transfer of points belonging to the E+I zone only.
!      Points in C zone are dropped.

!     Externals. 
!     ---------
!      none

!     Reference.
!     ---------
!      Arpege/Aladin documentation and also documentation of Arepeg/IFS

!     Author
!     ------
!      Alain Joly, CNRM/GMAP
!      2/10/92, original

!     Modifications.
!     -------------
!      Modified 02-09-06 : C. Moussy (JMA): tendency coupling
!      Modified 03-04-03 : P.Termonia -> Radnoti's new coupling design
!      Modified 03-10-01 : C.Moussy  fill GMVCPL,GMVSCPL,GFLCPL instead of
!                          GT3BUF, and allocate and fill Z00GMV,Z00GFL, Z00GMVS
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      B. Bochenek (Oct 2013): LDESWLS removed, new LBC architecture
!                              cubic interpolation
!      --------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!      -------------------------------------------------------------------- 

IMPLICIT NONE

INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KLON
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GMV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GMVS
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GFL
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDD01
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KEFRCL
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KSTEP
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KSTOP
LOGICAL                 ,INTENT(IN)    :: LDQCPL
LOGICAL                 ,INTENT(IN)    :: LDCCPL
LOGICAL                 ,INTENT(IN)    :: LDTENC
LOGICAL                 ,INTENT(IN)    :: LDALLTC
REAL(KIND=JPRB)         ,INTENT(IN)    :: PGT3GMV(:,:,:)
REAL(KIND=JPRB)         ,INTENT(IN)    :: PGT3GMVS(:,:)
REAL(KIND=JPRB)         ,INTENT(IN)    :: PGT3GFL(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PGMVCPL(:,:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PGMVSCPL(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PGFLCPL(:,:,:,:)

!      -------------------------------------------------------------------- 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      --------------------------------------------------------------------

#include "abor1.intfb.h"

!      --------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EPAK3W',0,ZHOOK_HANDLE)
!      --------------------------------------------------------------------

!     1.     PREPARATIONS
!            ------------

!      --------------------------------------------------------------------

!     2.     STORE COUPLING DATA
!            -------------------
IF (LDCCPL) THEN
  IF (KDD01 == 1) THEN

!   first coupling file
    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
  ELSEIF (KDD01 == 2) THEN

!   second coupling file
    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
  ELSEIF (KDD01 == 3) THEN

!   third coupling file
    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,3)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,3)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,3)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
  ELSEIF (KDD01 == 0) THEN
    IF (KSTEP/KEFRCL < 2) THEN

!     fourth coupling file
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,4)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,4)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,4)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)

    ELSEIF (KSTEP>=(KSTOP-KEFRCL)) THEN

!     last three coupling files
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,3)
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,3)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,4)

    ELSE

!     fifth and next coupling files
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)=PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)=PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,3)
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,3)=PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,4)
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,4)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)

      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)=PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)
      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)=PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,3)
      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,3)=PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,4)
      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,4)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)

      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,3)
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,3)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,4)
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,4)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)

    ENDIF
  ELSE
    CALL ABOR1('EPAK3W : INTERNAL ERROR KDD01')
  ENDIF
ELSEIF (LDQCPL) THEN
  IF (KDD01 == 1) THEN

!   first coupling file
    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)

  ELSEIF (KDD01 == 2) THEN

!   second coupling file
    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)

  ELSEIF (KDD01 == 0) THEN
    IF (KSTEP/KEFRCL >= 2) THEN

!   fourth and next coupling files
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)=PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)=PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,3)
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,3)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)

      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)=PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)
      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)=PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,3)
      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,3)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)

      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,3)
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,3)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)

    ELSE

!     third coupling file
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,3)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,3)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,3)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)

    ENDIF
  ELSE
    CALL ABOR1('EPAK3W : INTERNAL ERROR KDD01')
  ENDIF
ELSEIF (LDTENC.AND.LDALLTC) THEN
  PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,3)=PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)
  PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)=PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)
  PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)

  PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,3)=PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)
  PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)=PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)
  PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)

  PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,3)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)
  PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)
  PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
ELSE
  PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)=PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)
  PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)

  PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)=PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)
  PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)

  PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)
  PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
ENDIF

!      --------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EPAK3W',1,ZHOOK_HANDLE)
END SUBROUTINE EPAK3W

