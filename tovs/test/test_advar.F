      PROGRAM TEST_ADVAR  

! PURPOSE
! -------
!   Test program for 1dvar suite.

! AUTHOR
! ------
!   Tony McNally(?)
!   Rewritten in F90 to include new include files by Brett Harris (Sept 97).
!   Modified to accept multiple satellite series, id's and instrument types
!   by Rose Munro (Jan 98) 

! Declarations and Parameters for 1DVAR Suite
! -------------------------------------------

! Brett Harris (June 97)

#include "param_1dvar.h"

!  Common Blocks

#include "plotdat.h"

!  Input Variables to ADVAR

      INTEGER :: IS, NLEV
      LOGICAL :: LPRINT = .TRUE.

      REAL    :: PPSSAT, PTSSAT, PORSAT, PLSSAT, PU10SAT
      REAL    :: PV10SAT, PT2SAT, PHU2SAT
      REAL    :: PTSAT(JPRTLEV), PHUSAT(JPRTLEV), P1DIN(N1DIN)
      REAL    :: PPSAT(JPRTLEV), PCLASAT(JPRTLEV), PCLQSAT(JPRTLEV)

      INTEGER :: NFMCH, NCH1D
      INTEGER :: KFMCH(JPTCHAN), KCH1D(JPTCHAN)

!  Output Variables from ADVAR

      REAL    :: PRADM(JPTCHAN), PRADB(JPTCHAN)
      REAL    :: PRADS(JPTCHAN), P1DOUT(N1DOUT), ZDEP(JPTNLAY)

!  Local Variables

      REAL :: PROFIN(JPTLNPF), PROF(JPTLNPF)
      REAL :: PLEVS(JPRTLEV), PANGL

      INTEGER :: NSERIES1
      INTEGER :: NSATID1(1)
      INTEGER :: NSUBTYPE1(1)
      INTEGER :: KSERIES1(1)
      INTEGER :: KSATID1(1,1)
      INTEGER :: KSUBTYPE1(1,1)

      INTEGER :: DESCRIPTOR(3)

      INTEGER :: IPRT, JCH
      INTEGER :: IPL, IL, I

      REAL    :: XKMAX, XC

      INTEGER :: IUA = 1, IUOUT = 6

! Beginning of Routine.
! ---------------------

      NSERIES1  = 1
      NSATID1   = 1
      NSUBTYPE1 = 1

      PRINT *, 'Which satellite series do you want?'
      PRINT *, 'NOAA=1, METEOSAT=3 ,GOES=4' 
      READ  *,  KSERIES1(1)      
      IF ((KSERIES1(1) /= 1) .AND. (KSERIES1(1) /= 3) .AND.
     &    (KSERIES1(1) /= 4)) STOP 'Series number not allowed'

      PRINT *, 'Which satellite id do you want?'
      READ  *,  KSATID1(1,1)      

      SELECT CASE(KSERIES1(1))
        CASE(1)
          IF ((KSATID1(1,1) < 11) .OR. (KSATID1(1,1) > 14)) 
     &         STOP 'Satellite id not allowed'
        CASE(3)
          IF ((KSATID1(1,1) < 5) .OR. (KSATID1(1,1) > 6)) 
     &         STOP 'Satellite id not allowed'
        CASE(4)
          IF ((KSATID1(1,1) < 8) .OR. (KSATID1(1,1) > 9)) 
     &         STOP 'Satellite id not allowed'
      END SELECT

      PRINT *, 'Which instrument type do you want?'
      PRINT *, 'NOAA (TOVS = 1, RTOVS = 2), METEOSAT (1), GOES (1)'
      READ  *,  KSUBTYPE1(1,1)      

      SELECT CASE(KSERIES1(1))
        CASE(1)
          IF ((KSUBTYPE1(1,1) < 1) .OR. (KSUBTYPE1(1,1) > 2)) 
     &         STOP 'Instrument type not allowed'
        CASE(3)
          IF ((KSUBTYPE1(1,1) < 1) .OR. (KSUBTYPE1(1,1) > 1)) 
     &         STOP 'Instrument type not allowed'
        CASE(4)
          IF ((KSUBTYPE1(1,1) < 1) .OR. (KSUBTYPE1(1,1) > 1)) 
     &         STOP 'Instrument type not allowed'
      END SELECT

      DESCRIPTOR(1) = KSERIES1(1)
      DESCRIPTOR(2) = KSATID1(1,1)
      DESCRIPTOR(3) = KSUBTYPE1(1,1)

      PRINT *, 'Radiative transfer (0) or 1dvar (1)?'
      READ  *,  IS

      CALL SUADVAR(NLEV,PLEVS,1,1,NSERIES1,NSATID1,NSUBTYPE1,
     *             KSERIES1,KSATID1,KSUBTYPE1,1)
      PRINT *, 'SUADVAR COMPLETE:'

      OPEN(IUA,FILE='prof.dat',FORM='FORMATTED')     ! Get single profile      

      READ(IUA,*) PROF(1:JPTLNPF)                    ! Read in profile
      READ(IUA,*) P1DIN(1:N1DIN)                     ! Read observation

      IF ((KSERIES1(1) == 3) .OR. (KSERIES1(1) == 4)) THEN
        PRINT *, 'Zenith angle (degrees)?'
        READ *, PANGL
        P1DIN(13) = PANGL * 100.0
      END IF

      PPSAT(1:NLEV) = PLEVS(1:NLEV)
      PTSAT(1:NLEV) = PROF(1:NLEV)

      PHUSAT(1:NLEV-JPHUMLV)     = 2.5E-6
      PHUSAT(NLEV-JPHUMLV+1:NLEV)= EXP(PROF(NLEV+1:NLEV+JPHUMLV))*1.0E-3

      PT2SAT  = PROF(IOFS+1)
      PHU2SAT = EXP(PROF(IOFS+2))*1.0E-3
      PTSSAT  = PROF(IOFS+3)
      PPSSAT  = PROF(IOFS+4)*100.0
      PU10SAT = 5.
      PV10SAT = 10. 

      PLSSAT = 1.0 - P1DIN(20)        ! Reverse Model Land/Sea Flag

      CALL ADVAR(IS,DESCRIPTOR,P1DIN,NLEV,PPSAT,
     *           PTSAT,PHUSAT,PCLASAT,PCLQSAT,
     *           PU10SAT,PV10SAT,PPSSAT,PTSSAT,
     *           PT2SAT,PHU2SAT,PORSAT,PLSSAT,
     *           NFMCH,KFMCH,PRADM,PRADB,PRADS,
     *           NCH1D,KCH1D,P1DOUT,ZDEP,LPRINT)

      PRINT *, 'COMPUTED TB FROM ADVAR'
      PRINT 50, KFMCH(1:NFMCH)
      PRINT 51, PRADM(1:NFMCH)
      PRINT *, 'COMPUTED TB BIAS FROM ADVAR'
      PRINT 51, PRADB(1:NFMCH)
      PRINT *, 'COMPUTED TB SDEV FROM ADVAR'
      PRINT 51, PRADS(1:NFMCH)
 50   FORMAT(1X, / (1X,10I7))
 51   FORMAT(1X, / (1X,10F7.2))
 52   FORMAT(1X, / (1X,5E10.3))

      IF (IS == 1) THEN
        PRINT *, '1DVAR FAILURE OUTPUT=', P1DOUT(218)
        PRINT *, '1DVAR-FG THICKNESS DEPARTURES (m)='
        PRINT 51, ZDEP(1:JPTNLAY)
        PRINT *, 'P1DOUT ARRAY'
        PRINT 52, P1DOUT(1:250)
      ENDIF

      PRINT *, 'INCREMENTS or PROFILE (0/1)?'
      READ  *, IPL
      IF (IPL == 1)THEN
        OPEN(98,FILE='plot_1dvar_tret.dat',STATUS='UNKNOWN')   
        OPEN(99,FILE='plot_1dvar_qret.dat',STATUS='UNKNOWN')  
      ELSE
        OPEN(98,FILE='plot_1dvar_tinc.dat',STATUS='UNKNOWN')   
        OPEN(99,FILE='plot_1dvar_qinc.dat',STATUS='UNKNOWN')  
      ENDIF 

!     ***** CREATE "XMGR" FILE FOR PLOTTING RESULTS *****

!     ** TEMPERATURE **

      DO IL=11, 40   
        IF (IPL == 1) THEN
          WRITE(98,61) P1DOUT((IL-1)*5+2),
     *                 -1.0*(P1DOUT((IL-1)*5+1)/100.0)
        ELSE
          WRITE(98,61) P1DOUT((IL-1)*5+3)-P1DOUT((IL-1)*5+2),
     *                 -1.0*(P1DOUT((IL-1)*5+1)/100.0)
        ENDIF 
      ENDDO  
 60   FORMAT(1X, / (1X,5F12.4))
 61   FORMAT(1X,5F12.4)

      WRITE(98,*) '&'             
      DO IL=11, 40   
        IF (IPL == 1) THEN
          WRITE(98,61) P1DOUT((IL-1)*5+3), 
     *                 -1.0*(P1DOUT((IL-1)*5+1)/100.0)   
        ELSE
          WRITE(98,61) CORT(31,IL), -1.0*(P1DOUT((IL-1)*5+1)/100.0)
        ENDIF 
      ENDDO

!     ** JACOBIAN **

      xkmax = 0
      DO IL=1, 40
        IF (ABS(PKTN(IL)) > xkmax) xkmax = PKTN(IL)
      ENDDO
      WRITE(98,*) '&'             
      DO IL=11, 40   
        IF (IPL == 1) THEN
!         WRITE(98,61) P1DOUT((IL-1)*5+3), -1.0*(P1DOUT((IL-1)*5+1)/100.0)   
        ELSE
          WRITE(98,61) PKTN(IL)/xkmax, -1.0*(P1DOUT((IL-1)*5+1)/100.0)
        ENDIF 
      ENDDO

!     ** MOISTURE **

      WRITE(99,*) '&'             
      DO IL=11, 40   
        IF (IPL == 1) THEN
          WRITE(99,61) 1000.0*P1DOUT((IL-1)*5+4),
     *                 -1.0*(P1DOUT((IL-1)*5+1)/100.0)

        ELSE
          WRITE(99,61) 1000.0*P1DOUT((IL-1)*5+5) 
     *                 - 1000.0*P1DOUT((IL-1)*5+4),
     *                 -1.0*(P1DOUT((IL-1)*5+1)/100.0)   
        ENDIF
      ENDDO
      WRITE(99,*) '&'             
      DO IL=11, 40   
        IF (IPL == 1) THEN
          WRITE(99,61) 1000.0*P1DOUT((IL-1)*5+5),
     *                 -1.0*(P1DOUT((IL-1)*5+1)/100.0)

        ELSE
          IF (IL < 26) THEN
            XC = 0.0
          ELSE
            XC = CORQ(6,IL-25)
          ENDIF
          WRITE(99,61) XC, -1.0*(P1DOUT((IL-1)*5+1)/100.0) 
        ENDIF  
      ENDDO

!     ** JACOBIAN **

      WRITE(99,*) '&'             
      DO IL=11, 40   
        IF (IPL == 1) THEN
!         WRITE(99,61) 1000.0*P1DOUT((IL-1)*5+5), -1.0*(P1DOUT((IL-1)*5+1)/100.0)

        ELSE
          IF (IL < 26) THEN
            XC = 0.0
          ELSE
            XC = PKTN(IL+15)
          ENDIF
          WRITE(99,61) XC/xkmax, -1.0*(P1DOUT((IL-1)*5+1)/100.0) 
        ENDIF  
      ENDDO
      WRITE(99,*) '&'             

      END PROGRAM TEST_ADVAR
      
      SUBROUTINE ABOR1(CDTEXT)    ! Dummy routine to match IFS routine
 
      CHARACTER(LEN=*) :: CDTEXT
      
      WRITE(6,'(1X,A,1X,A)') 'ABORT!! ',CDTEXT
      CALL ABORT
      RETURN
      END SUBROUTINE ABOR1

