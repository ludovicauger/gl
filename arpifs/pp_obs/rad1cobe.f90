      SUBROUTINE RAD1COBE(KCURPO,KSERIES,KSATID,KSUBTYPE,
     *      KDATOB,PLASAT,KSSIOB,KFOV,
     *      PTSAT,PHUSAT,PTSSAT,PRED) 

! ROUTINE.
! --------
!    RAD1COBE

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     ESTIMATE BIAS AND SDEV FOR LEVEL-1C RADIANCE OBSERVATIONS AND LOAD
!     INTO "ROBSAR ARRAY" FOR LATER USE BY ANALYSIS

! INPUT.
! ------
!    KSERIES/KSATID/KSUBTYPE descriptors                                       
!    PLASAT     - observation lattitude     
!    KSSIOB     - observation sensor indicator                     
!    KFOV       - observation field of view                        
!    PTSAT      - array of model temperature profile (K)
!    PHUSAT     - array of model humidity profile (Kg/Kg)
!    PTSSAT     - model surface skin temperature (K)

! OUTPUT.
! -------
!    NONE

! EXTERNALS.
! ----------
!    NONE

! AUTHOR.
! -------
! Tony McNally (may 98) 

      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMHLN   ,NCMBLN   ,NCMNLV  ,
     &  NCM1BCP13A,NCM1BCP14A,NCM1BCP15A,NCM1BCP16A
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMPPP   ,NCMTORB ,
     &            NCMFOE   ,NCMOER   ,NCMRBLN  ,NCMTORB
      USE YOMDIMO  , ONLY : NLSAT    ,NPNAV    ,NMXTCH  ,NPNSSV
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMTVRAD , ONLY : MNSERIES  ,MNSATID   ,MNSUBTYPE ,
     &                      MKSERIES  ,MKSATID   ,MKSUBTYPE

      INTEGER, INTENT(IN)  :: KSERIES,KSATID,KSUBTYPE,KFOV,KSSIOB,KDATOB
      REAL,    INTENT(IN)  :: PTSSAT, PLASAT
      REAL,    INTENT(IN)  :: PTSAT(NLSAT), PHUSAT(NLSAT)
      REAL PAV(NLSAT,NPNAV,1), PSSV(NPNSSV,1)
      REAL PBIAS(NMXTCH),PSDEV(NMXTCH),DUMMY1D(110),PRED(8,1)
      INTEGER KCH(NMXTCH)

      INTEGER, PARAMETER :: JPKZ = KIND(PSDEV)

#include "fcobs.h"

      IMXCH=NMXTCH
      DO IC=1,IMXCH
       KCH(IC)=IC
      ENDDO
      ILSAT=NLSAT
      PAV(:,:,:)=0.0
      PSSV(:,:)=0.0
      PBIAS=0.0 

C     0.0 Evaluate indices in available list associated with data type
C     ------------------------------------------------------------
      DO I = 1, MNSERIES
        IF (MKSERIES(I) == KSERIES) EXIT
      END DO
      DO J = 1, MNSATID(I)
        IF (MKSATID(I,J) == KSATID) EXIT
      END DO
      DO K = 1, MNSUBTYPE(I)
        IF (MKSUBTYPE(I,K) == KSUBTYPE) EXIT
      END DO

C     1.0 Compute bias from model input
C     ---------------------------------
C     (must simulate 1DVAR input to utilize GETBIAS routine)
      DO IL=1,ILSAT
        PAV(IL,1,1)=PTSAT(IL)
        PAV(IL,2,1)=PHUSAT(IL)
      ENDDO
      PSSV(1,1)=PTSSAT
      DUMMY1D(2)=KDATOB/10000
      DUMMY1D(3)=(KDATOB-nint(DUMMY1D(2))*10000)/100
      DUMMY1D(4)=mod( (KDATOB-nint(DUMMY1D(2))*10000) ,
     &  nint(DUMMY1D(3)*100) )
      DUMMY1D(8)=PLASAT
      DUMMY1D(13)=KFOV 
      CALL GETBIAS(I,J,K,KSCPOS,DUMMY1D,PAV,
     *             PSSV,IMXCH,KCH,PBIAS,PRED,IFAIL)

C     2.0 Load biases and obs err. into ROBSAR
C     ----------------------------------------
      INLV = INTREA(ROBSAR(KCURPO+NCMNLV))
      IPOS = KCURPO + INTREA(ROBSAR(KCURPO+NCMHLN))
      IBLN = INTREA(ROBSAR(KCURPO+NCMBLN))

      DO JNLV = 1,INLV                  !loop over all body entries (20ir/4mw)
        ILEV = IPOS+(JNLV-1)*IBLN       !start position for body
        IND = AINT(ROBSAR(ILEV+NCMPPP)) !chan # from body

        IF(KSSIOB.EQ.0)THEN !HIRS

          DO INN = 1,20 
C           PBIAS(INN)=0.0   !-1.0*REAL(INN)/10.0
            PSDEV(INN)=REAL(INN,JPKZ)/10.0
            IF(INN.EQ.IND) THEN !chan # eq chan # from body
              ROBSAR(ILEV+NCMOER) = PSDEV(INN)
              ROBSAR(ILEV+NCMFOE) = PSDEV(INN)*2.0
              ROBSAR(ILEV+NCMFBL+NCMRBLN+NCMTORB)=PBIAS(INN)
            ENDIF
          ENDDO

        ELSE IF(KSSIOB.EQ.1)THEN !MSU

          DO INN = 1,4  
C           PBIAS(INN+20)=0.0   !-1.0*REAL(INN+20)/10.0
            PSDEV(INN+20)=REAL(INN+20,JPKZ)/10.0
            IF(INN.EQ.IND) THEN !chan # eq chan # from body
              ROBSAR(ILEV+NCMOER) = PSDEV(INN+20)
              ROBSAR(ILEV+NCMFOE) = PSDEV(INN+20)*2.0
              ROBSAR(ILEV+NCMFBL+NCMRBLN+NCMTORB)=PBIAS(INN+20)
            ENDIF
          ENDDO

        ELSE IF(KSSIOB.EQ.3)THEN !AMSU-A
          DO INN = 1,15
C           PBIAS(INN+27)=0.0   
            IF(INN.GT.4.AND.INN.NE.15)THEN
            PSDEV(INN+27)=1.0                
            ELSE
            PSDEV(INN+27)=10.0                    
            ENDIF
            IF(INN.EQ.IND) THEN !chan # eq chan # from body
              ROBSAR(ILEV+NCMOER) = PSDEV(INN+27)
              ROBSAR(ILEV+NCMFOE) = PSDEV(INN+27)
              ROBSAR(ILEV+NCMFBL+NCMRBLN+NCMTORB)=PBIAS(INN+27)
            ENDIF
          ENDDO

        ELSE IF(KSSIOB.EQ.4)THEN !AMSU-B

          DO INN = 1,5
C           PBIAS(INN+42)=0.0   !-1.0*REAL(INN+42)/10.0
            PSDEV(INN+42)=REAL(INN+42,JPKZ)/10.0
            IF(INN.EQ.IND) THEN !chan # eq chan # from body
              ROBSAR(ILEV+NCMOER) = PSDEV(INN+42)
              ROBSAR(ILEV+NCMFOE) = PSDEV(INN+42)*2.0
              ROBSAR(ILEV+NCMFBL+NCMRBLN+NCMTORB)=PBIAS(INN+42)
            ENDIF
          ENDDO


        ENDIF

      ENDDO

      RETURN
      END


