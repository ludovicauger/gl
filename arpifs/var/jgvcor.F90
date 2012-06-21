SUBROUTINE JGVCOR(PSP3DG,PSP2DG,KSPSTA,KSPEND,LDIR)

!**** *JGVCOR*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!           PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!           ERROR CORRELATION MATRICES
!           AND MULTIPLY OR DIVIDE BY THE SQUARE ROOT OF THE EIGENVALUES

!**   INTERFACE.
!     ----------

!        *CALL* *JGVCOR(...)*

!        PSP3DG  Columns of 3d variables                (input/output)
!        PSP2DG  2d variables                           (input/output)
!        KSPSTA  First Spectral column                  (input)
!        KSPEND  Last Spectral column                   (input)
!        LDIR    T=> multiply by eigenvalues, F=> divide (input)

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *MATMUL* = Fortran 90 intrinsic
!             *MXVA*   = Matrix times Vector

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        E. ANDERSSON  *ECMWF*

!     MODIFICATIONS.
!     --------------
!     Original: 94-03-03 CVART1I based on CVARU1I by BILL HECKLEY
!     Modified  94-09-20 F. Bouttier : rename to JGVCORI (to do only vert
!                                  correls) and multitask on M (not N)
!     Modified  95-06-06 L.Isaksen  Reordering of spectral arrays
!     Modified  95-12-15 M.Hamrud   Removed ref. to LNONSEP
!     Modified  96-05-05 L.Isaksen  Adapted for Message Passing
!     Modified  96-07-25 E.Andersson Fujitsu vectorisation
!     Modified  96-08-27 J. Derber  Implement Ps correlations
!     Modified  97-09-05 E. Holm    Included ozone
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        B.Chapnik 03-Mar-2006 Phasing w/ 30R2, merging w/ ejgvcor

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NFLEVG, NSMAX, NMSMAX
USE YOMJG    , ONLY : N_SPJB_VARS, SPJB_VARS_INFO, VCORS
USE YOMMP    , ONLY : MYSETV   ,NPTRSV
USE YOMLAP   , ONLY : NVALUE
USE YEMLAP   , ONLY : MVALUE
USE YOMGRB   , ONLY : NGRBT, NGRBLNSP
!USE YOM_YGFL , ONLY : YQ
USE YOMGSTATS, ONLY : LSYNCSTATS
IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP3DG(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP2DG(:,:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEND 
LOGICAL,           INTENT(IN)    :: LDIR
! === END OF INTERFACE BLOCK ===
REAL(KIND=JPRB) :: ZSPG(NFLEVG,KSPSTA:KSPEND)
REAL(KIND=JPRB) :: ZSPG2(NFLEVG+1,KSPSTA:KSPEND),ZSPG3(NFLEVG+1,KSPSTA:KSPEND)

INTEGER(KIND=JPIM) :: IN, JLEV, JNM,I,J, JFIELD, IPTJB, IPTJB_LNSP, IKSTAR, IM, III
REAL(KIND=JPRB) :: ZHOOK_HANDLE


#include "fkstar.h"

#include "abor1.intfb.h"


!     ------------------------------------------------------------------

!*    1.    LOOP OVER ALL SPECTRAL COLUMNS
!           ------------------------------

IF (LHOOK) CALL DR_HOOK('JGVCOR',0,ZHOOK_HANDLE)

IPTJB_LNSP=HUGE(IPTJB_LNSP)
DO JFIELD=1,N_SPJB_VARS
  IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
    IPTJB_LNSP = SPJB_VARS_INFO(JFIELD)%IPTJB
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*    2.  DIVIDE BY THE SQUARE ROOT OF THE EIGENVALUES AND
!*        TRANSFORM FROM EIGENVECTOR SPACE TO MODEL ETA LEVELS
!         ----------------------------------------------------

 IF (.NOT. LSYNCSTATS) CALL GSTATS(1097,0)
!!OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IN,I,J,JLEV,JFIELD,IPTJB)
DO JNM=KSPSTA,KSPEND
  IN=NVALUE(JNM-1+NPTRSV(MYSETV))

 IF (LELAM) THEN  
   IM=MVALUE(JNM-1+NPTRSV(MYSETV))
   IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
   III=IKSTAR
 ELSE
   III=IN
 ENDIF
  
  DO JFIELD=1,N_SPJB_VARS
    IPTJB=SPJB_VARS_INFO(JFIELD)%IPTJB

    IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN

!*    UN-BALANCED MASS OR (TEMPERATURE,SURFACE PRESSURE)

      IF (IPTJB_LNSP==HUGE(IPTJB_LNSP)) THEN
        CALL ABOR1 ('T IS IN Jb, BUT LNSP IS NOT')
      ENDIF

      DO JLEV=1,NFLEVG
        ZSPG2(JLEV,JNM)=PSP3DG(JLEV,JNM,IPTJB)
      ENDDO
      ZSPG2(NFLEVG+1,JNM)=PSP2DG(JNM,IPTJB_LNSP)
      DO I=1,NFLEVG+1
        ZSPG3(I,JNM)=0.0_JPRB
        DO J=1,NFLEVG+1
          ZSPG3(I,JNM)=ZSPG3(I,JNM)+VCORS(JFIELD)%EVECS(J,I,III)*ZSPG2(J,JNM)
        ENDDO
      ENDDO
      DO JLEV=1,NFLEVG+1
        IF (LDIR) THEN
          ZSPG3(JLEV,JNM)=ZSPG3(JLEV,JNM)*VCORS(JFIELD)%EVALS(JLEV,III)
        ELSE
          ZSPG3(JLEV,JNM)=ZSPG3(JLEV,JNM)/VCORS(JFIELD)%EVALS(JLEV,III)
        ENDIF
        ZSPG2(JLEV,JNM)=0.0_JPRB
      ENDDO
      DO J=1,NFLEVG+1
        DO I=1,NFLEVG+1
          ZSPG2(I,JNM)=ZSPG2(I,JNM)+VCORS(JFIELD)%EVECS(I,J,III)*ZSPG3(J,JNM)
        ENDDO
      ENDDO
      DO JLEV=1,NFLEVG
        PSP3DG(JLEV,JNM,IPTJB)=ZSPG2(JLEV,JNM)
      ENDDO
      PSP2DG(JNM,IPTJB_LNSP)=ZSPG2(NFLEVG+1,JNM)

    ELSEIF (.NOT.SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN

!*    3D FIELDS (BUT NOT T)
      DO I=1,NFLEVG
        ZSPG(I,JNM)=0.0_JPRB
        DO J=1,NFLEVG
          ZSPG(I,JNM)= &
             & ZSPG(I,JNM)+VCORS(JFIELD)%EVECS(J,I,III)*PSP3DG(J,JNM,IPTJB)
        ENDDO
      ENDDO
      DO JLEV=1,NFLEVG
        IF (LDIR) THEN
          ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)*VCORS(JFIELD)%EVALS(JLEV,III)
        ELSE
          ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)/VCORS(JFIELD)%EVALS(JLEV,III)
        ENDIF
        PSP3DG(JLEV,JNM,IPTJB)=0.0_JPRB
      ENDDO
      DO J=1,NFLEVG
        DO I=1,NFLEVG
          PSP3DG(I,JNM,IPTJB)= &
             & PSP3DG(I,JNM,IPTJB)+VCORS(JFIELD)%EVECS(I,J,III)*ZSPG(J,JNM)
        ENDDO
      ENDDO
 
    ELSEIF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE/=NGRBLNSP) THEN

!*    2D FIELDS (BUT NOT LNSP)
      ZSPG(1,JNM)= VCORS(JFIELD)%EVECS(1,1,III)*PSP2DG(JNM,IPTJB)
      IF (LDIR) THEN
        ZSPG(1,JNM)=ZSPG(1,JNM)*VCORS(JFIELD)%EVALS(1,III)
      ELSE
        ZSPG(1,JNM)=ZSPG(1,JNM)/VCORS(JFIELD)%EVALS(1,III)
      ENDIF
      PSP2DG(JNM,IPTJB)= VCORS(JFIELD)%EVECS(1,1,III)*ZSPG(1,JNM)

    ENDIF
  ENDDO
ENDDO
!!OMP END PARALLEL DO
CALL GSTATS(1097,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGVCOR',1,ZHOOK_HANDLE)
END SUBROUTINE JGVCOR
