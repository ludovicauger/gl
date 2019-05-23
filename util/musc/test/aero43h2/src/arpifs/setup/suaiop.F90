SUBROUTINE SUAIOP

!     To read aerosol optical properties: mass extinction RSWAME, RLWAME,
!     asymmetry RSWAAS, RLWAAS and single-scattering albedo RSWASS, RLWASS
!     from ASCII file NULAIOP => RADAIOP.
!     Arrays are functions of (aerosoltype, wavelength, rel.humidity) 
!     L.Rontu 15 September 2018
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULAIOP, NULOUT
USE YOMMP0    ,ONLY : NPROC, MYPROC
USE MPL_MODULE,ONLY : MPL_BROADCAST
USE YOMTAG    ,ONLY : MTAGRAD
USE YOAIOP   , ONLY : RSWAME, RLWAME, RSWAAS, RLWAAS, RSWASS, RLWASS, &
     &                RSWWL,  RSUNFR, RLWWL, RRH, NAEROS, NWAVLW, NWAVSW, &
     &                NRELHU
!     ------------------------------------------------------------------

IMPLICIT NONE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

LOGICAL,SAVE    :: LLFIRSTCALL = .TRUE.
INTEGER         :: IA, JAE, JWL, JRH, NWL, IRH, IRH1, IDUM
REAL            :: RDUM
CHARACTER*80    :: ROWIN
CHARACTER*3     :: CTAG, CDUM, CTAG1
CHARACTER*2     :: CWL
LOGICAL         :: CONREAD

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('SUAIOP',0,ZHOOK_HANDLE)


IF(LLFIRSTCALL) THEN

   ALLOCATE(RSWAME(NAEROS,NWAVSW,NRELHU))
   ALLOCATE(RLWAME(NAEROS,NWAVLW,NRELHU))
   ALLOCATE(RSWAAS(NAEROS,NWAVSW,NRELHU))
   ALLOCATE(RLWAAS(NAEROS,NWAVLW,NRELHU))
   ALLOCATE(RSWASS(NAEROS,NWAVSW,NRELHU))
   ALLOCATE(RLWASS(NAEROS,NWAVLW,NRELHU))
   ALLOCATE(RSWWL (NWAVSW))
   ALLOCATE(RSUNFR(NWAVSW))
   ALLOCATE(RLWWL (NWAVLW))
   ALLOCATE(RRH   (NRELHU))

   IF( MYPROC==1 )THEN

      RLWAME(:,:,:)=0._JPRB
      RSWAME(:,:,:)=0._JPRB
      RLWAAS(:,:,:)=0._JPRB
      RSWAAS(:,:,:)=0._JPRB
      RLWASS(:,:,:)=0._JPRB
      RSWASS(:,:,:)=0._JPRB
      
      RRH (:) = (/ &
           &  0.1_JPRB, 0.2_JPRB, 0.3_JPRB,  0.4_JPRB, 0.5_JPRB, 0.6_JPRB, &
           &  0.7_JPRB, 0.8_JPRB, 0.85_JPRB, 0.9_JPRB, 0.95_JPRB, 1.0_JPRB  &
           &  /)
      RSWWL (:) = (/ &
           & 0.200E-06,0.263E-06,0.345E-06,0.442E-06,0.625E-06,0.778E-06,1.242E-06,1.299E-06, &
           & 1.626E-06,1.942E-06,2.151E-06,2.500E-06,3.077E-06,3.846E-06                      & ! , 1.2195E-06, &
           &  /)
      RSUNFR (:) = (/ &                                            ! 14 fractions of solar spectrun at TOA
           & 0.00225105_JPRB, &                                                                     !1, 0%
           & 0.03665504_JPRB, 0.09464472_JPRB, &                                                    !2, 13%
           & 0.25375430_JPRB, &                                                                     !3, 25%
           & 0.15946759_JPRB, 0.25269468_JPRB, &                                                    !4, 41%
           & 0.01775560_JPRB, 0.07523013_JPRB, 0.04065612_JPRB, 0.01639185_JPRB, 0.01734347_JPRB, & !5, 18% 
           & 0.01488434_JPRB, 0.00885058_JPRB, 0.00942053_JPRB &                                    !6, 3%
           &  /)
      RLWWL (:) = (/ &
           &  3.08E-06, 3.85E-06, 4.20E-06, 4.44E-06, 4.81E-06, 5.56E-06, 6.76E-06, 7.19E-06, &
           &  8.47E-06, 9.26E-06,10.20E-06,12.20E-06,14.29E-06,15.87E-06,20.00E-06,28.57E-06  & !, 1000E-06
           &  /)

!      CONREAD=.TRUE.
      OPEN(NULAIOP,FILE="RADAIOP",ACTION="READ",ERR=1000)
     
!      DO WHILE (CONREAD) 
      DO WHILE (.TRUE.) 
         READ(NULAIOP,"(A80)",END=1002, ERR=1001) ROWIN
!         WRITE(NULOUT,'(A,I5,A80)') 'suaiop myproc reading RADAIOP: ',MYPROC, ROWIN
!         READ(NULAIOP,"(A80)",ERR=1001,END=1002) ROWIN
         !WRITE(666,'(A80)') ROWIN
         READ(ROWIN(1:3),"(A3)") CTAG
         !WRITE(666,"(A3)") CTAG
         READ(ROWIN(20:22),"(A3)") CTAG1
        
!        SELECT CASE (CTAG)

!        CASE("Sea")
         IF(CTAG == "Sea") THEN
           READ(ROWIN(18:21),"(I4)") IA
           READ(ROWIN(30:37),"(I8)") IRH1
           IRH1=IRH1+1
           IA=IA+1
           READ(NULAIOP,"(A80)",ERR=1001) ROWIN
           READ(ROWIN(6:7),"(A2)") CWL
           IF (CWL == "LW") THEN
              NWL=16
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      &RDUM,IDUM  
                 !WRITE(666,*)     IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      !&RDUM,IDUM  
              ENDDO
           ELSEIF (CWL == "SW") THEN
              NWL=14
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      &RDUM,IDUM  
                 !WRITE(666,*)     IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      !&RDUM,IDUM  
              ENDDO
           ENDIF
!           CONREAD=.TRUE.

         ELSEIF(CTAG == "Org".and.CTAG1 == "phi") THEN
!        CASE("Org")
           READ(ROWIN(23:26),"(I4)") IA
           READ(ROWIN(35:43),"(I8)") IRH1
           IRH1=IRH1+1
           IA=IA+7
           READ(NULAIOP,"(A80)") ROWIN
           READ(ROWIN(6:7),"(A2)") CWL
           IF (CWL == "LW") THEN
              NWL=16
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      & RDUM,IDUM  
                 !WRITE(666,*) IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      !&RDUM,IDUM  
              ENDDO
           ELSEIF (CWL == "SW") THEN
              NWL=14
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      &RDUM,IDUM  
                 !WRITE(666,*)     IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      !&RDUM,IDUM  
              ENDDO              
           ENDIF
!           CONREAD=.TRUE.

! organic hydrophobic IRH1 = 2 == RH=0.2
!           READ(ROWIN(18:21),"(I4)") IA
!           READ(ROWIN(30:37),"(I8)") IRH1
        ELSEIF(CTAG == "Org".and.CTAG1 == "pho") THEN
           IRH1=2
           IA=8
           READ(NULAIOP,"(A80)") ROWIN
           READ(ROWIN(6:7),"(A2)") CWL
           IF (CWL == "LW") THEN
              NWL=16
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      & RDUM,IDUM  
                 !WRITE(666,*) IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      !&RDUM,IDUM  
              ENDDO
              DO IRH=3,NRELHU
                 RLWAME(IA,:,IRH)=RLWAME(IA,:,IRH1)
                 RLWAAS(IA,:,IRH)=RLWAAS(IA,:,IRH1)
                 RLWASS(IA,:,IRH)=RLWASS(IA,:,IRH1)
              ENDDO
              RLWAME(IA,:,1)=RLWAME(IA,:,IRH1)
              RLWAAS(IA,:,1)=RLWAAS(IA,:,IRH1)
              RLWASS(IA,:,1)=RLWASS(IA,:,IRH1)
           ELSEIF (CWL == "SW") THEN
              NWL=14
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      &RDUM,IDUM  
                 !WRITE(666,*)     IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      !&RDUM,IDUM  
              ENDDO              
              DO IRH=3,NRELHU
                 RSWAME(IA,:,IRH)=RSWAME(IA,:,IRH1)
                 RSWAAS(IA,:,IRH)=RSWAAS(IA,:,IRH1)
                 RSWASS(IA,:,IRH)=RSWASS(IA,:,IRH1)
              ENDDO
              RSWAME(IA,:,1)=RSWAME(IA,:,IRH1)
              RSWAAS(IA,:,1)=RSWAAS(IA,:,IRH1)
              RSWASS(IA,:,1)=RSWASS(IA,:,IRH1)
           ENDIF
!           CONREAD=.TRUE.

!        CASE("Sul")
         ELSEIF(CTAG=="Sul") THEN
           READ(ROWIN(18:21),"(I4)") IA
           READ(ROWIN(30:37),"(I8)") IRH1
           IA=11 
           IRH1=IRH1+1
           READ(NULAIOP,"(A80)") ROWIN
           READ(ROWIN(6:7),"(A2)") CWL
           IF (CWL == "LW") THEN
              NWL=16
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      &RDUM,IDUM  
                 !WRITE(666,*)      IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      !&RDUM,IDUM  
              ENDDO
           ELSEIF (CWL == "SW") THEN
              NWL=14
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      &RDUM,IDUM  
                 !WRITE(666,*)      IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      !&RDUM,IDUM  
              ENDDO
           ENDIF
!           CONREAD=.TRUE.
        
!        CASE("Des")
         ELSEIF(CTAG=="Des") THEN  
           READ(ROWIN(18:21),"(I4)") IA
           IA=IA+4
           IRH1=1
           READ(NULAIOP,"(A80)") ROWIN
           READ(ROWIN(6:7),"(A2)") CWL
           IF (CWL == "LW") THEN
              NWL=16
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      &IDUM  
                 !WRITE(666,*)    IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      !&IDUM  
              ENDDO
              DO IRH=1,NRELHU
                 RLWAME(IA,:,IRH)=RLWAME(IA,:,IRH1)
                 RLWAAS(IA,:,IRH)=RLWAAS(IA,:,IRH1)
                 RLWASS(IA,:,IRH)=RLWASS(IA,:,IRH1)
              ENDDO
           ELSEIF (CWL == "SW") THEN
              NWL=14
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      &IDUM  
                 !WRITE(666,*)     IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      !&IDUM  
              ENDDO
              DO IRH=1,NRELHU
                 RSWAME(IA,:,IRH)=RSWAME(IA,:,IRH1)
                 RSWAAS(IA,:,IRH)=RSWAAS(IA,:,IRH1)
                 RSWASS(IA,:,IRH)=RSWASS(IA,:,IRH1)
              ENDDO
           ENDIF
!           CONREAD=.TRUE.
        
        ELSEIF(CTAG == "Bla".and.CTAG1 == "phi") THEN
           
!        CASE("Bla")  Hydrophilic, in fact not depending yet on humidity and same as hydrophobic (10) 
           READ(NULAIOP,"(A80)") ROWIN
           READ(ROWIN(6:7),"(A2)") CWL
           IA=9 
           IRH1=1
           IF (CWL == "LW") THEN
              NWL=16
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      &IDUM
                 !WRITE(666,*)     IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      !&IDUM  
              ENDDO
              DO IRH=1,NRELHU
                 RLWAME(IA,:,IRH)=RLWAME(IA,:,IRH1)
                 RLWAAS(IA,:,IRH)=RLWAAS(IA,:,IRH1)
                 RLWASS(IA,:,IRH)=RLWASS(IA,:,IRH1)
              ENDDO
           ELSEIF (CWL == "SW") THEN
              NWL=14
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      &IDUM  
                 !WRITE(666,*)     IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      !&IDUM  
              ENDDO
              DO IRH=1,NRELHU
                 RSWAME(IA,:,IRH)=RSWAME(IA,:,IRH1)
                 RSWAAS(IA,:,IRH)=RSWAAS(IA,:,IRH1)
                 RSWASS(IA,:,IRH)=RSWASS(IA,:,IRH1)
              ENDDO
           ENDIF
           
        ELSEIF(CTAG == "Bla".and.CTAG1 == "pho") THEN
!  CASE("Bla") hydrophobic, same as previous   
           READ(NULAIOP,"(A80)") ROWIN
           READ(ROWIN(6:7),"(A2)") CWL
           IA=10 
           IRH1=1
           IF (CWL == "LW") THEN
              NWL=16
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      &IDUM
                 !WRITE(666,*)     IDUM,IDUM,RDUM,CDUM,RDUM,RLWAME(IA,JWL,IRH1),RLWAAS(IA,JWL,IRH1),RLWASS(IA,JWL,IRH1),&
                      !&IDUM  
              ENDDO
              DO IRH=1,NRELHU
                 RLWAME(IA,:,IRH)=RLWAME(IA,:,IRH1)
                 RLWAAS(IA,:,IRH)=RLWAAS(IA,:,IRH1)
                 RLWASS(IA,:,IRH)=RLWASS(IA,:,IRH1)
              ENDDO
           ELSEIF (CWL == "SW") THEN
              NWL=14
              !write(666,*) 'CTAG, CTAG1, CWL NWL, IRH1, IA: ',CTAG, CTAG1, CWL ,NWL, IRH1, IA
              DO JWL=NWL,1,-1
                 READ(NULAIOP,*) IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      &IDUM  
                 !WRITE(666,*)     IDUM,IDUM,RDUM,CDUM,RDUM,RSWAME(IA,JWL,IRH1),RSWAAS(IA,JWL,IRH1),RSWASS(IA,JWL,IRH1),&
                      !&IDUM  
              ENDDO
              DO IRH=1,NRELHU
                 RSWAME(IA,:,IRH)=RSWAME(IA,:,IRH1)
                 RSWAAS(IA,:,IRH)=RSWAAS(IA,:,IRH1)
                 RSWASS(IA,:,IRH)=RSWASS(IA,:,IRH1)
              ENDDO
           ENDIF
           CONREAD=.TRUE.
        ELSE
           CONREAD=.TRUE.
        ENDIF
     ENDDO
     
  ELSE
     RETURN     
  ENDIF

ENDIF

  
! ------------------------------------------------------------------

1000 CONTINUE
CALL ABOR1("SUAIOP:ERROR OPENING FILE RADAIOP")

1001 CONTINUE
CALL ABOR1("SUAIOP:ERROR READING FILE RADAIOP")

1002 CONTINUE

     LLFIRSTCALL = .FALSE.
     CONREAD = .FALSE.
     
     WRITE(NULOUT,*) 'suaiop: MYPROC = ', MYPROC, 'NPROC = ', NPROC, &
          & 'LLFIRSTCALL = ', LLFIRSTCALL

     IF( NPROC > 1 )THEN
!      IF (.FALSE.) THEN
        CALL MPL_BROADCAST (RSWAME,MTAGRAD,1,CDSTRING='SUAIOP:')
        CALL MPL_BROADCAST (RLWAME,MTAGRAD,1,CDSTRING='SUAIOP:')
        CALL MPL_BROADCAST (RSWAAS,MTAGRAD,1,CDSTRING='SUAIOP:')
        CALL MPL_BROADCAST (RLWAAS,MTAGRAD,1,CDSTRING='SUAIOP:')
        CALL MPL_BROADCAST (RSWASS,MTAGRAD,1,CDSTRING='SUAIOP:')
        CALL MPL_BROADCAST (RLWASS,MTAGRAD,1,CDSTRING='SUAIOP:')
        CALL MPL_BROADCAST (RSWWL ,MTAGRAD,1,CDSTRING='SUAIOP:')
        CALL MPL_BROADCAST (RLWWL ,MTAGRAD,1,CDSTRING='SUAIOP:')
        CALL MPL_BROADCAST (RRH   ,MTAGRAD,1,CDSTRING='SUAIOP:')
     ENDIF
  
  !WRITE(666,*)'RSWAME(IA JWL IRH1) ',RSWAME
  !WRITE(666,*)'RLWAME(IA JWL IRH1) ',RLWAME
  !WRITE(666,*)'RSWAAS(IA JWL IRH1) ',RSWAAS
  !WRITE(666,*)'RLWAAS(IA JWL IRH1) ',RLWAAS
  !WRITE(666,*)'RSWASS(IA JWL IRH1) ',RSWASS
  !WRITE(666,*)'RLWASS(IA JWL IRH1) ',RLWASS

     WRITE(NULOUT,*) 'suaiop: RSWWL ',RSWWL
     WRITE(NULOUT,*) 'suaiop: RLWWL ',RLWWL
     WRITE(NULOUT,*) 'suaiop: RRH ',RRH
  
IF (LHOOK) CALL DR_HOOK('SUAIOP',1,ZHOOK_HANDLE)
RETURN

END SUBROUTINE SUAIOP
