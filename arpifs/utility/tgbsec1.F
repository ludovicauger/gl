      SUBROUTINE TGBSEC1(KSEC1,KLEN1,KUDATE,KUSSSS,KUCONF,KUSTOP,
     &                   KSTEPINI,PTSTEP,KULOUT)

#ifdef DOC

!**** *TGBSEC1*   - Routine to translate grib section 1 into date for Arpege/Ifs

!     Purpose.
!     --------
!           Initialize date of model
!**   Interface.
!     ----------
!        *CALL* *TGBSEC1

!        Explicit arguments :
!        --------------------
!          KSEC1 : grib section 1  
!          KLEN1 : dimension of KSEC1
!          KUDATE: date in model           
!          KUSSSS: time in model           
!          KUCONF: configuration            
!          KUSTOP: number of time step for the model
!          KSTEPINI: initial step in hours
!          PTSTEP: time step lenght in model 
!          KULOUT: output unit number                

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SUARG.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-01-04
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)
      INTEGER, INTENT(IN)  :: KLEN1, KSEC1(KLEN1)
      INTEGER, INTENT(IN)  :: KUCONF, KUSTOP, KULOUT
      REAL,    INTENT(IN)  :: PTSTEP
      INTEGER, INTENT(OUT) :: KUDATE, KUSSSS ,KSTEPINI

      INTEGER ILMO(12)
!     ------------------------------------------------------------------

!*        1. Preparations

      ZEPS=1.E-10
      ISHOUR=3600

!*        2. Translate date and time 

      KUDATE=(KSEC1(21)-1)*10**6+KSEC1(10)*10**4+
     &                KSEC1(11)*10**2+KSEC1(12)
      KUSSSS=ISHOUR*KSEC1(13)

!*        3. Update the current date and time with forecast time

      IF(KUCONF.EQ.2 .OR. (KUCONF/100).EQ.1) THEN
        IYYYY=(KSEC1(21)-1)*10**2 + KSEC1(10)
        IMM=KSEC1(11)
        IDD=KSEC1(12)
        IHOUR=KSEC1(13)
        IF(KSEC1(15).EQ.1) THEN
          ITDIV=1
        ELSEIF(KSEC1(15).EQ.0) THEN
          ITDIV=60
        ELSE
          ITDIV=0
          WRITE(KULOUT,*) 'NEITHER HOURS OR MINUTES'
          CALL ABOR1('TGBSEC1: ABOR1 CALLED')
        ENDIF
        IHOUR1=MOD(IHOUR+KSEC1(16)/ITDIV,24)
        KSTEPINI=KSEC1(16)/ITDIV
        WRITE(KULOUT,FMT='('' GRIB IY IM ID IH:'',I6,3I3,
     &                     '' NEW HOUR:'',I3)')
     &                         IYYYY,IMM,IDD,IHOUR,IHOUR1
        WRITE(KULOUT,FMT='('' KSTEPINI :'',I6)') KSTEPINI
        IF(IHOUR+KSEC1(16)/ITDIV.GE.24) THEN
          CALL UPDCAL(IDD,IMM,IYYYY,1,ID1,IM1,IYYYY1,ILMO,KULOUT)
        ELSE
          IYYYY1=IYYYY
          IM1=IMM
          ID1=IDD
        ENDIF
        WRITE(KULOUT,FMT='('' NEW DATE:'',I6,2I3)') IYYYY1,IM1,ID1
        KUDATE=IYYYY1*10**4+IM1*10**2+ID1
        KUSSSS=ISHOUR*IHOUR1
      ENDIF

!*        3. Set initial date for sensitivity calculations

      IF (IABS(KUCONF)/100.EQ.8) THEN
        IF (KUSTOP.LT.0 .OR. PTSTEP.LT.ZEPS) THEN
          WRITE (KULOUT,*)
     &     'TIME STEP AND LENGTH OF INTEGRATION MUST BE SET'
          WRITE (KULOUT,*)
     &     'ON THE COMMAND LINE FOR THIS CONFIGURATION.'
          CALL ABOR1('TGBSEC1: ABOR1 CALLED')
        ENDIF

        IYMD= KUDATE
        ICD = IYMD2CD(IYMD,IRET)
        IF(IRET.NE.0) CALL ABOR1('TGBSEC1:CALL TO IYMD2CD FAILED')
        INSSS= KSEC1(13)*ISHOUR + KSEC1(14)*60
        ISECRUN =  KUSTOP * PTSTEP

        IF (KSEC1(15).EQ.0) THEN
          IUNIT = 60
        ELSEIF (KSEC1(15).EQ.1) THEN
          IUNIT = ISHOUR
        ELSEIF (KSEC1(15).EQ.2) THEN
          IUNIT = 86400
        ELSE
          IUNIT =0
          WRITE(KULOUT,*) 'NEITHER HOURS OR MINUTES'
          CALL ABOR1('TGBSEC1: ABOR1 CALLED')
        ENDIF

        ISSS = INSSS - ISECRUN + KSEC1(16)*IUNIT
        DO WHILE (ISSS.LT.0) 
          ISSS = ISSS+86400
          ICD  = ICD-1
        ENDDO

        IF (ICD.LE.0) THEN
          WRITE(KULOUT,*) 'START DATE IN DIFFERENT CENTURY'
          CALL ABOR1('TGBSEC1: ABOR1 CALLED')
        ENDIF

        IYMD = ICD2YMD(ICD,IRET)
        IF(IRET.NE.0) CALL ABOR1('TGBSEC1:CALL TO ICD2YMD FAILED')
        KUDATE = IYMD
        KUSSSS = ISSS
      ENDIF

      RETURN
      END SUBROUTINE TGBSEC1
      


