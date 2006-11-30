SUBROUTINE CPEQMS(KLONN,KLONX,KDLON,KGLN,KGLX,KFX,LDV,&
 & KULOUT,PI,KLOEN,PRLATI,KSTAGP,KBDYSZ,&
 & PGELAM,PGELAT,PGM,PRW,CDF,PC)  

#ifdef DOC

!**** *CPEQMS*  - Computes the average and the quadratic average
!                 of a grid-point field on a package of latitudes of
!                 the work sphere, taking account of the map factor
!                 in order to have a true average on not dilated sphere.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CPEQMS( ... )

!        Explicit arguments :
!        --------------------
!           Input arguments:
!             KLONN,KLONX:    - Dimensions for longitude
!                               KLONN < or = 1; KLONX > or = KDLON.
!             KDLON:          - Maximum number of longitudes.
!             KGLN:           - Lower latitude.
!             KGLX:           - Upper latitude.
!             KFX:            - Number of fields.
!             LDV:            - .T.: global average of the KFX fields computed.
!             KULOUT:         - Output logical unit.
!             PI:             - Number PI=3.1415926...
!             KLOEN:          - KLOEN(JGL): actual number of longitudes
!                                           for latitude JGL.
!             PRLATI:         - Latitude in radians on work sphere.
!             KSTAGP:         - start position for each latitude.
!             KBDYSZ:         - dimension for geometrical arrays.
!             PGELAM:         - Geographical longitude in radians.
!             PGELAT:         - Geographical latitude in radians.
!             PGM:            - Map factor.
!             PRW:            - Gauss weights.
!             CDF:            - Identification names of fields.
!             PC:             - Fields to be averaged.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!       None.
!       Called by CPREP2.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD. (METEO-FRANCE/CNRM/GMAP).

!     Modifications.
!     --------------
!        Original : 93-12-29
!        Modified JAN 1996 at ECMWF: redimensioning geometrical arrays
!           PGELAM, PGELAT and PGM.
!        Modified 01-01-12 by K. YESSAD: bugfix for DM 1 proc.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBDYSZ 
INTEGER(KIND=JPIM)               :: KLONN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KLONX ! Argument NOT used
LOGICAL           ,INTENT(IN)    :: LDV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOEN(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRLATI(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTAGP(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(KBDYSZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAT(KBDYSZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KBDYSZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRW(KGLN:KGLX) 
CHARACTER(LEN=17) ,INTENT(IN)    :: CDF(KFX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC(KDLON*(KGLX-KGLN+1),KFX) 
!     INPUT:
REAL(KIND=JPRB) :: ZUSLOEN(KGLN:KGLX)
REAL(KIND=JPRB) :: ZSGM(KGLN:KGLX)
REAL(KIND=JPRB) :: ZPCM(KGLN:KGLX,KFX)
REAL(KIND=JPRB) :: ZPCMM(KFX)
REAL(KIND=JPRB) :: ZPCQ(KGLN:KGLX,KFX)
REAL(KIND=JPRB) :: ZPCQQ(KFX)
REAL(KIND=JPRB) :: ZPCN(KGLN:KGLX,KFX,3)
REAL(KIND=JPRB) :: ZPCNN(KFX,3)
REAL(KIND=JPRB) :: ZPCX(KGLN:KGLX,KFX,3)
REAL(KIND=JPRB) :: ZPCXX(KFX,3)

INTEGER(KIND=JPIM) :: INDEX, JF, JGL, JLON

REAL(KIND=JPRB) :: ZPCMMM, ZPCQQQ, ZSGMM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!        1.  PRELIMINARY PRINTS.
!        -----------------------

IF (LHOOK) CALL DR_HOOK('CPEQMS',0,ZHOOK_HANDLE)
WRITE (KULOUT,*)
WRITE (KULOUT,'(1X,A,I3,A,I3)')&
 & 'AVERAGES BETWEEN LATITUDES KGLN=',KGLN,' TO KGLX=',KGLX  
WRITE (KULOUT,'(1X,A,F16.10,A)')&
 & 'LATITUDE KGLN CORRESPONDS TO ',(180._JPRB/PI)*PRLATI(KGLN),' DEGRES.'  
WRITE (KULOUT,'(1X,A,F16.10,A)')&
 & 'LATITUDE KGLX CORRESPONDS TO ',(180._JPRB/PI)*PRLATI(KGLX),' DEGRES.'  
WRITE (KULOUT,*)

!        2.  AVERAGE OF (1/MAP FACTOR)**2.
!        ---------------------------------

DO JGL=KGLN,KGLX
  ZUSLOEN(JGL)=1.0_JPRB/REAL(KLOEN(JGL),JPRB)
ENDDO

ZSGMM=0.0_JPRB
DO JGL=KGLN,KGLX
  ZSGM(JGL)=0.0_JPRB
  DO JLON=1,KLOEN(JGL)
    ZSGM(JGL)=ZSGM(JGL)+(1.0_JPRB/PGM(JLON-1+KSTAGP(JGL)))**2
  ENDDO
  ZSGM(JGL)=ZSGM(JGL)*ZUSLOEN(JGL)
  ZSGMM=ZSGMM+PRW(JGL)*ZSGM(JGL)
ENDDO

WRITE (KULOUT,'(1X,A,1X,E20.14)')&
 & 'AVERAGE OF THE INVERSE OF (MAP FACTOR ** 2):',ZSGMM  

!        3.  AVERAGE OF FIELD PC.
!        ------------------------

WRITE (KULOUT,*)

ZPCMMM=0.0_JPRB

DO JF=1,KFX

  ZPCMM(JF)=0.0_JPRB
  INDEX=0
  DO JGL=KGLN,KGLX
    ZPCM(JGL,JF)=0.0_JPRB
    DO JLON=1,KLOEN(JGL)
      ZPCM(JGL,JF)=ZPCM(JGL,JF)&
       & +PC(INDEX+JLON,JF)*(1.0_JPRB/PGM(JLON-1+KSTAGP(JGL)))**2  
    ENDDO
    INDEX=INDEX+KLOEN(JGL)
    ZPCM(JGL,JF)=ZPCM(JGL,JF)*ZUSLOEN(JGL)
    ZPCMM(JF)=ZPCMM(JF)+PRW(JGL)*ZPCM(JGL,JF)
  ENDDO
  ZPCMMM=ZPCMMM+ZPCMM(JF)
  ZPCMM(JF)=ZPCMM(JF)/ZSGMM

  WRITE (KULOUT,'(1X,A,A,A,E20.14)')'AVERAGE OF ',CDF(JF),':',ZPCMM(JF)

ENDDO

IF (LDV) THEN
  ZPCMMM=ZPCMMM/REAL(KFX,JPRB)
  WRITE (KULOUT,'(1X,A,A,A,A,A,E20.14)')&
   & 'GLOBAL AVERAGE OF FIELDS',CDF(1),' TO',CDF(KFX),':',ZPCMMM  
ENDIF

!        4.  QUADRATIC AVERAGE OF FIELD PC.
!        ----------------------------------

WRITE (KULOUT,*)

ZPCQQQ=0.0_JPRB

DO JF=1,KFX

  ZPCQQ(JF)=0.0_JPRB
  INDEX=0
  DO JGL=KGLN,KGLX
    ZPCQ(JGL,JF)=0.0_JPRB
    DO JLON=1,KLOEN(JGL)
      ZPCQ(JGL,JF)=ZPCQ(JGL,JF)&
       & +(PC(INDEX+JLON,JF)**2)*(1.0_JPRB/PGM(JLON-1+KSTAGP(JGL)))**2  
    ENDDO
    INDEX=INDEX+KLOEN(JGL)
    ZPCQ(JGL,JF)=ZPCQ(JGL,JF)*ZUSLOEN(JGL)
    ZPCQQ(JF)=ZPCQQ(JF)+PRW(JGL)*ZPCQ(JGL,JF)
  ENDDO
  ZPCQQQ=ZPCQQQ+ZPCQQ(JF)
  ZPCQQ(JF)=SQRT(ZPCQQ(JF)/ZSGMM)

  WRITE (KULOUT,'(1X,A,A,A,E20.14)')&
   & 'QUADRATIC AVERAGE OF ',CDF(JF),':',ZPCQQ(JF)  

ENDDO

IF (LDV) THEN
  ZPCQQQ=ZPCQQQ/(REAL(KFX,JPRB)*ZSGMM)
  WRITE (KULOUT,'(1X,A,A,A,A,A,E20.14)')&
   & 'GLOBAL QUADRATIC AVERAGE OF FIELDS',&
   & CDF(1),' TO',CDF(KFX),':',ZPCQQQ  
ENDIF

!        5.  MIN AND MAX OF FIELD PC.
!        ----------------------------

WRITE (KULOUT,*)

DO JF=1,KFX

  ZPCNN(JF,1)=PC(1,JF)
  ZPCNN(JF,2)=PGELAM(KSTAGP(KGLN))
  ZPCNN(JF,3)=PGELAT(KSTAGP(KGLN))
  ZPCXX(JF,1)=PC(1,JF)
  ZPCXX(JF,2)=PGELAM(KSTAGP(KGLN))
  ZPCXX(JF,3)=PGELAT(KSTAGP(KGLN))
  INDEX=0
  DO JGL=KGLN,KGLX
    ZPCN(JGL,JF,1)=PC(INDEX+1,JF)
    ZPCN(JGL,JF,2)=PGELAM(KSTAGP(JGL))
    ZPCN(JGL,JF,3)=PGELAT(KSTAGP(JGL))
    ZPCX(JGL,JF,1)=PC(INDEX+1,JF)
    ZPCX(JGL,JF,2)=PGELAM(KSTAGP(JGL))
    ZPCX(JGL,JF,3)=PGELAT(KSTAGP(JGL))
    DO JLON=1,KLOEN(JGL)
      IF (PC(INDEX+JLON,JF) < ZPCN(JGL,JF,1)) THEN
        ZPCN(JGL,JF,1)=PC(INDEX+JLON,JF)
        ZPCN(JGL,JF,2)=PGELAM(JLON-1+KSTAGP(JGL))
        ZPCN(JGL,JF,3)=PGELAT(JLON-1+KSTAGP(JGL))
      ENDIF
      IF (PC(INDEX+JLON,JF) > ZPCX(JGL,JF,1)) THEN
        ZPCX(JGL,JF,1)=PC(INDEX+JLON,JF)
        ZPCX(JGL,JF,2)=PGELAM(JLON-1+KSTAGP(JGL))
        ZPCX(JGL,JF,3)=PGELAT(JLON-1+KSTAGP(JGL))
      ENDIF
    ENDDO
    INDEX=INDEX+KLOEN(JGL)
    IF (ZPCN(JGL,JF,1) < ZPCNN(JF,1)) THEN
      ZPCNN(JF,1)=ZPCN(JGL,JF,1)
      ZPCNN(JF,2)=ZPCN(JGL,JF,2)
      ZPCNN(JF,3)=ZPCN(JGL,JF,3)
    ENDIF
    IF (ZPCX(JGL,JF,1) > ZPCXX(JF,1)) THEN
      ZPCXX(JF,1)=ZPCX(JGL,JF,1)
      ZPCXX(JF,2)=ZPCX(JGL,JF,2)
      ZPCXX(JF,3)=ZPCX(JGL,JF,3)
    ENDIF
  ENDDO

  WRITE (KULOUT,'(1X,A,A,A,E20.14)')'MINIMUM OF ',CDF(JF),':',ZPCNN(JF,1)
  WRITE (KULOUT,'(1X,A,A,A,F16.10,A)')&
   & 'GEOGRAPHICAL LONGITUDE OF MINIMUM OF ',CDF(JF),':'&
   & ,(180._JPRB/PI)*ZPCNN(JF,2),' DEGRES.'  
  WRITE (KULOUT,'(1X,A,A,A,F16.10,A)')&
   & 'GEOGRAPHICAL LATITUDE OF MINIMUM OF ',CDF(JF),':'&
   & ,(180._JPRB/PI)*ZPCNN(JF,3),' DEGRES.'  
  WRITE (KULOUT,'(1X,A,A,A,E20.14)')'MAXIMUM OF ',CDF(JF),':',ZPCXX(JF,1)
  WRITE (KULOUT,'(1X,A,A,A,F16.10,A)')&
   & 'GEOGRAPHICAL LONGITUDE OF MAXIMUM OF ',CDF(JF),':'&
   & ,(180._JPRB/PI)*ZPCXX(JF,2),' DEGRES.'  
  WRITE (KULOUT,'(1X,A,A,A,F16.10,A)')&
   & 'GEOGRAPHICAL LATITUDE OF MAXIMUM OF ',CDF(JF),':'&
   & ,(180._JPRB/PI)*ZPCXX(JF,3),' DEGRES.'  

ENDDO

IF (LHOOK) CALL DR_HOOK('CPEQMS',1,ZHOOK_HANDLE)
END SUBROUTINE CPEQMS

