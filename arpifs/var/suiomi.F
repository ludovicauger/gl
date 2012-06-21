      SUBROUTINE SUIOMI(KULOUT)

!**** *SUIOMI*   - Routine to initialize minimisation IO scheme

!     Purpose.
!     --------
!           Initialize minimisation IO scheme
!**   Interface.
!     ----------
!        *CALL* *SUIOMI(KULOUT) (from SU0YOMA)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMIOMI

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-03-6
!        R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        F. Bouttier  : 94-07-28 Check NMUPD vs NMTRA if LINMEM
!        L. Isaksen   : 95-06-06 Reordering of spectral arrays
!        L. Isaksen   : 96-02-20 NFLEV --> NFLEVL
!        F. Bouttier  : 96-05-30 now NMTRA is computed from NMUPD
!        F. Rabier    : 98-01-06 add check on NCONF for warm start
!        E. Andersson : 98-07-06 TOVS control variable
!        R. Randriamampianina : 97-05  3DVAR ALADIN
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFPASS   ,NF3D     ,NFD2D    ,
     &            NSEFRE
      USE YOMCT0   , ONLY : LELAM    ,NCONF
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMIOMI  , ONLY : CFVATRA  ,NFVATRA  ,NBLIOMI  ,NBLIODK  ,
     &            NMUPD    ,NMTRA    ,LINMEM   ,LWARM
      USE YOMVAR   , ONLY : NITER    ,NINFRA   ,NUPTRA   ,LTOVSCV
      USE YOMCVA   , ONLY : NVATOV   ,NVATOVV

      IMPLICIT  NONE
      INTEGER, INTENT(IN) :: KULOUT
#include "namiomi.h"
      INTEGER IFIDIM
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

!        1.1 Set implicit default values

      LINMEM=.TRUE.
      LWARM=.FALSE.
      IF (NUPTRA>0.AND.NCONF.EQ.131) LWARM=.TRUE.
      NBLIOMI=1
      NBLIODK=1
      NBLIODK=1
      NMUPD=10
      NFVATRA=9
      CFVATRA='VATRH'

!        1.2 Modify default values according to LECMWF

      IF (LECMWF .AND. NITER.LE.10) NMUPD=NITER-1

!        1.3   Modify values according to namelist

      CALL POSNAM(NULNAM,'NAMIOMI')
      READ(NULNAM,NAMIOMI)

!        1.4   Force the expected diminution of the cost function if LWARM

      IF(LWARM) NINFRA=100

!     ------------------------------------------------------------

!*       2.1   Set size of the working array depending on the
!              incore/disk option for the minimisation algorithm.

!     This is the size of the control variable
      IFIDIM=((NF3D-NFPASS)*NFLEVL+NFD2D)*NSEFRE
      IF(LTOVSCV)IFIDIM=IFIDIM+NVATOV*NVATOVV

      IF(.NOT.LINMEM) THEN
        WRITE(NULOUT,*) 'Setting up I/O scheme for M1QN3 minimizer'
        NBLIOMI=((2*IFIDIM-1)/512+1)*512
        NBLIODK=((IFIDIM-1)/512+1)*512
        NBLIODK=((IFIDIM-1)/512+1)*512
        NMTRA = 6*IFIDIM+NMUPD
      ELSE
        WRITE(NULOUT,*) 'Setting up incore space for M1QN3 minimizer'
!         Compute minimal NMTRA value in DIS mode for required number of 
!         incore updates. Ref.: eq.(4) in m1qn3 v2.0b documentation (INRIA)
        IF (LELAM) THEN
          NMTRA=4*4*IFIDIM+NMUPD*(2*IFIDIM+1)
        ELSE
          NMTRA=4*IFIDIM+NMUPD*(2*IFIDIM+1)
        ENDIF
      ENDIF

!     ---------------------------------------------------------------

!*       3.    Print final values.
!              -------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMIOMI '')')
      WRITE(UNIT=KULOUT,FMT='('' NBLIOMI = '',I8,'' NMUPD = '',I6
     &     ,'' NBLIODK = '',I8,'' LINMEM = '',L2)')
     & NBLIOMI,NMUPD,NBLIODK,LINMEM
      WRITE(KULOUT,*) ' LWARM=',LWARM,'  ( NUPTRA=',NUPTRA,')'
      WRITE(UNIT=KULOUT,FMT='('' NMTRA = '',I7,''   CFVATRA = '',A35)')
     & NMTRA,CFVATRA

      RETURN
      END SUBROUTINE SUIOMI
