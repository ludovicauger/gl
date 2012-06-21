      SUBROUTINE CHAOBSIO

!**** *CHAIBSIO * - Routine to redefine obs. i/o units

!     Purpose.
!     --------
!           Redefine some parts of common YOMLUN and define YOMCUN

!**   Interface.
!     ----------
!        *CALL* *CHAOBSIO

!        Explicit arguments :
!        --------------------
!        none


!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LMESSP
      USE YOMLUN   , ONLY : NULOUT   ,NCMAFL
      USE YOMCUN   , ONLY : CMAFILES
      USE YOMVWRK  , ONLY : CFVCMA   ,LURWRK
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT LOGICAL(L)
      CHARACTER*6 CLNUM

!        1.    REDFINE OBS. I/O AND INTRODUCE OBS. UNIT NAMES
!              ----------------------------------------------

      DO JFILE = 1 , 26
        NCMAFL  (JFILE)=20

        IFILE = JFILE
        IF (LMESSP) THEN
          WRITE(CLNUM,'(I2.2,A1,I3.3)') IFILE,'.',MYPROC
        ELSE
          WRITE(CLNUM,'(I2.2)') IFILE
        ENDIF
        CMAFILES(JFILE) = 'cmat'//CLNUM
        IF(LURWRK) THEN
          CALL SEARCHB(IDEX,CFVCMA)
          IDEX=IDEX-1
          IF(IDEX.NE.0) THEN
            CMAFILES(JFILE) = CFVCMA(1:IDEX)//'/'//'cmat'//CLNUM
          ENDIF
        ENDIF
      ENDDO
!     ------------------------------------------------------------------

!        2.    Print OBS. I/O.
!              ---------------

      WRITE(UNIT=NULOUT,FMT='('' REDEFINED OBS. I/O UNITS'')')
      DO JU  =  1 , 26
        WRITE(UNIT=NULOUT,FMT='('' NCMAFL('',I2,'')='',I3,
     &   '' CMAFILES('',I2,'')='',A)')
     &   JU,NCMAFL(JU),JU,CMAFILES(JU)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CHAOBSIO

