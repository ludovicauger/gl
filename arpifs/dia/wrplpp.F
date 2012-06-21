      SUBROUTINE WRPLPP(CDCONF)

!**** *WRPLPP*  - writes out the pressure level post-processed fields

!     PURPOSE.
!     --------
!        Code and write out, either to the FDB or to 
!     an ARPEGE file, the pressure level post-processed fields.

!**   INTERFACE.
!     ----------
!        *CALL* *WRPLPP(CDCONF)

!        EXPLICIT ARGUMENTS :     CDCONF - configuration of call
!        --------------------


!        IMPLICIT ARGUMENTS :      
!        --------------------      

!     METHOD.
!     -------
!        See documentation

!     EXTERNALS.
!     ----------
!         WRPLPPG    - write out in GRIB
!         WRPLPPASM  - write out to ARPEGE file

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-04-20
!        Modified 91-05-21 by A.Lasserre-Bigorry (scalar variables)
!        =23-10-91= Filenames for NCONF=151, Erik Andersson.
!        =01-06-92= Direct grid point output (movies) Pascal LAMBOLEY.
!        Modified 31/5/92 C. Periard, A. Joly, 'modern pp fields'
!       Modified  94-06-20 M.Hamrud (split in two routines, one for
!       writing out in GRIB, one for ARPEGE file output)  
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LGRBOP   ,LFPOS    ,LALLOPR
      USE YOMAUXB  , ONLY : GAUXBUF

      IMPLICIT LOGICAL(L)
      CHARACTER*1 CDCONF

!     ------------------------------------------------------------------

!*       1.    CALL APPROPRIATE OUTPUT ROUTINE
!              -------------------------------


!*       1.1   GRIB OUTPUT
      IF(LGRBOP.AND.(.NOT.LFPOS)) THEN
        CALL WRPLPPG(CDCONF)
      ENDIF   

!*       1.2   ARPEGE FILE OUTPUT
      IF(.NOT.LGRBOP) THEN
        CALL WRPLPPASM(CDCONF)
      ENDIF

!*     2.   AUXILIARY BUFFER GAUXBUF NO LONGER NEEDED.
!           ------------------------------------------

      IF (ALLOCATED(GAUXBUF)) THEN
        IF (LALLOPR) WRITE(NULOUT,9) 'GAUXBUF   '
        DEALLOCATE (GAUXBUF)
      ENDIF

 9    FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE WRPLPP
