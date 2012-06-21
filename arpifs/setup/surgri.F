      SUBROUTINE SURGRI(KULNAM,KULOUT,KDGL,KDGSA,KDGEN,KLOEN)

!**** *SURGRI*  - Routine to read or compute NLOEN from Namelist

!     Purpose.
!     --------
!        Reads from namelist NRGRI,which corresponds to NLOEN without
!        extra-rows, this interface is necessary because
!     static dimensioning seems necessary for namelists ; compute also
!     the reduced grid according to the allowed rate of aliasing given
!     in namelist

!**   Interface.
!     ----------

!     *CALL* SURGRI(KULNAM,KULOUT,KDGL,KLOEN)
!        Explicit arguments :
!        --------------------
!     KULNAM:  LOGICAL UNIT FOR NAMELIST
!     KULOUT:  LOGICAL UNIT FOR OUTPUT
!     KDGL  :  NUMBER OF GAUSSIAN LATITUDES
!     KDGSA :  as NDGSA of YOMDIM
!     KDGEN :  as NDGEN of YOMDIM

!     KLOEN :  as NLOEN of YOMGEM

!        Implicit arguments :
!        --------------------
!        COMMON YOMARG

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department DOcumentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-03-18
!        Modified : 93-04-28 by R. El Khatib (common block for NAMRGRI)
!        Modified by R. El Khatib  :93-05-06 Set-up through command line
!        Modified : 93-06-2  by P. Courtier imposes symmetric grid
!        Modified : 93-02-07 by R. El Khatib (computation of the reduced grid)
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : LIOLPOL
      USE PARDIM   , ONLY : JPMXGL
      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDLON    ,NSMAX
      USE YOMLEG   , ONLY : RPNM     ,RW       ,NPMS
      USE YOMRGRI  , ONLY : NRGRI    ,RALIAS
      USE YOMIOS   , ONLY : NLEI3D   ,NSPOLEGD

      IMPLICIT LOGICAL(L)
#include "namrgri.h"
      INTEGER KLOEN(KDGSA:KDGEN)
      REAL PPNM(NLEI3D,NSPOLEGD)
      REAL ZGR(0:(NDLON-1)/3,NDGNH,2)
      REAL ZORTH(0:NSMAX,0:NSMAX),ZONE(0:NSMAX,0:NSMAX)
      INTEGER IFFTP0(NDLON)
      INTEGER ILOEN(NDGNH)

!     ------------------------------------------------------------------

!*         0. READ NAMELIST
!          ----------------

      IF(KDGL.GE.JPMXGL)THEN
        CALL ABOR1('SURGRI')
      ENDIF

      RALIAS=-4.
      CALL POSNAM(KULNAM,'NAMRGRI')
      READ(KULNAM,NAMRGRI)
      WRITE(KULOUT,FMT='('' COMMON YOMRGRI'')')
      WRITE(KULOUT,FMT='(''   RALIAS = '',F4.0)') RALIAS
!     ------------------------------------------------------------------

! Computation of reduced grid temporarily (?) disabled

      IF (.FALSE.) THEN 

!*         2. COMPUTE REDUCED GRID
!          ------------------------


!          2.1 Check orthogonality of polynomials
        INMAX=MIN((NDLON-1)/3,NSMAX)
        WRITE(KULOUT,*) ' INMAX = ',INMAX
!     Check orthogonality of polynomials up to IOMAX with those within INMAX
!     IOMAX=NSMAX ==> quadratic grid IF NSMAX=INMAX*1.5 (oversized NSMAX)
!     IOMAX=INMAX ==> linear grid
        DO JM1=0,NSMAX
          DO JM2=0,NSMAX
            ZONE(JM1,JM2)=0.0
          ENDDO  
        ENDDO 
        DO JM=0,NSMAX
          ZONE(JM,JM)=1.0
        ENDDO   
        DO JO=1,2
          IF(JO.EQ.1)THEN
            IOMAX=NSMAX
          ELSE
            IOMAX=INMAX
          ENDIF
          DO JM=0,INMAX
            DO JN1=JM,INMAX
              DO JN2=JM,IOMAX
                ZORTH(JN1,JN2)=0.
              ENDDO
            ENDDO
            DO JGL=NDGNH,1,-1
              IF (LIOLPOL) THEN
                DO JN1=JM,INMAX
                  DO JN2=JM,IOMAX
                    ZORTH(JN1,JN2)=ZORTH(JN1,JN2)+
     &               PPNM(JGL,NPMS(JM)+NSMAX+2-JN1)*
     &               PPNM(JGL,NPMS(JM)+NSMAX+2-JN2)
     &               *REAL(1+(-1)**MOD(JN1-JM,2)
     &               *(-1)**MOD(JN2-JM,2))
     &               *RW(JGL)
                  ENDDO
                ENDDO
              ELSE
                DO JN1=JM,INMAX
                  DO JN2=JM,IOMAX
                    ZORTH(JN1,JN2)=ZORTH(JN1,JN2)+
     &               RPNM(JGL,NPMS(JM)+NSMAX+2-JN1)*
     &               RPNM(JGL,NPMS(JM)+NSMAX+2-JN2)
     &               *REAL(1+(-1)**MOD(JN1-JM,2)
     &               *(-1)**MOD(JN2-JM,2))
     &               *RW(JGL)
                  ENDDO
                ENDDO
              ENDIF
              ZMAX=-1.
              DO JN1=JM,INMAX
                DO JN2=JM,IOMAX
                  ZMAX=MAX(ZMAX,ABS(ZORTH(JN1,JN2)-ZONE(JN1,JN2)))
                ENDDO
              ENDDO
              ZGR(JM,JGL,JO)=ZMAX
            ENDDO
          ENDDO
        ENDDO
        DO JO=1,2
          IF(JO.EQ.1)THEN
            IOMAX=NSMAX
          ELSE
            IOMAX=INMAX
          ENDIF
          DO JM=0,INMAX
            DO JGL=NDGNH,1,-1
              ZGR(JM,JGL,JO)=LOG10(ZGR(JM,JGL,JO))
            ENDDO
          ENDDO  
        ENDDO       

!          2.2 Compute reduced grid
        CALL SUFFTP(NDLON,IFFTP0)
        DO JGL=1,NDGNH
!     linear grid
          DO JM=INMAX,0,-1
            IF ((ZGR(JM,MIN(NDGNH,JGL+1),2)).GE.-12.)THEN
              ILOEN(JGL)=2*MIN(JM+1,INMAX)+1
              GO TO  223
            ENDIF
          ENDDO
 223      CONTINUE
!     quadratic grid
          DO JM=INMAX,0,-1
            IF ((ZGR(JM,MIN(NDGNH,JGL+1),1)).GE.RALIAS)THEN
              ILOEN(JGL)=MAX(ILOEN(JGL),3*MIN(JM+1,INMAX)+1)
              GO TO  225
            ENDIF
          ENDDO
 225      CONTINUE
          IBFFT=ILOEN(JGL)
!     fft compatibility
          DO J=ILOEN(JGL),NDLON
            IF (IFFTP0(J).EQ.0)THEN
              ILOEN(JGL)=J
              GO TO  229
            ENDIF
          ENDDO
 229      CONTINUE
        ENDDO

        DO J=1,NDGNH
          NRGRI(J)=ILOEN(J)
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*         3. MODIFY REDUCED GRID ACCORDING TO NAMELIST
!          --------------------------------------------

      CALL POSNAM(KULNAM,'NAMRGRI')
      READ(KULNAM,NAMRGRI)
      DO J=1,(KDGL+1)/2
        KLOEN(J)=NRGRI(J)
      ENDDO
      DO J=1,KDGL/2
        KLOEN(KDGL+1-J)=NRGRI(J)
      ENDDO

      IF(KDGSA.LE.0)THEN
        KLOEN(0)=KLOEN(1)
        KLOEN(KDGL+1)=KLOEN(KDGL)
      ENDIF

      DO JGL=1,NDGNH
        WRITE(KULOUT,FMT='(''   NRGRI('',I3,'')='',I3)')
     &   JGL,NRGRI(JGL)
      ENDDO
      ILOTOT=0
      DO JGL=1,NDGL
        ILOTOT=ILOTOT+NRGRI(JGL)
      ENDDO
      WRITE(KULOUT,FMT='('' NUMBER OF POINTS ON REDUCED GRID = '',I6
     & )') ILOTOT
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SURGRI
