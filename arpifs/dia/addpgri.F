      SUBROUTINE ADDPGRI(CDRECNM,KBLOCK,KDATA,KLEN)

!**** *ADDPGRI* - DDH output : add data to integer block for pseudogrib

!     Purpose.
!     --------
!     To prepare for output of DDH in pseudo grib format. Adds data
!     to integer part and a record name to the character part.

!**   Interface.
!     ----------
!        *CALL* *ADDPGRI(..)*

!        Explicit arguments :     CDRECNM - record name
!        --------------------     KBLOCK  - block number
!                                 KDATA   - data
!                                 KLEN    - number of data words

!        Implicit arguments :      None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-01
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMPGO   , ONLY : NPTCH    ,NPTIN    ,NPTIND   ,NLENNAM  ,
     &            NLENIND  ,NLENINT  ,NLENCHA
      USE YOMPGOM  , ONLY : CHAPG    ,NINDPG   ,NINTPG

      IMPLICIT LOGICAL(L)
      CHARACTER CDRECNM*(*)
      INTEGER   KDATA(KLEN)

!     ------------------------------------------------------------------


!*       1.  ADD RECORD NAME AND CORRESPONDING ENTRY IN INDEX.
!            -------------------------------------------------

      IF(KBLOCK.EQ.1) THEN
        IPTCHB=NPTCH
        IPTCHE=NPTCH+NLENNAM-1
        ILEN=MIN(LEN(CDRECNM),NLENNAM)
        IF(IPTCHE.LE.NLENCHA) THEN
          CHAPG(IPTCHB:IPTCHE)=CDRECNM(1:ILEN)
          NPTCH=IPTCHE+1
        ELSE
          WRITE(NULOUT,*)' CHARACTER SECTION FOR PSEUDO-GRIB TO SHORT'
          CALL ABOR1('ADDPGRI')
        ENDIF

        IF(NPTIND+2.LE.NLENIND) THEN
          NPTIND=NPTIND+1
          NINDPG(NPTIND)=-NPTIN
          NPTIND=NPTIND+1
          NINDPG(NPTIND)=KLEN
        ELSE
          WRITE(NULOUT,*)' INDEX SECTION FOR PSEUDO-GRIB TO SHORT'
          CALL ABOR1('ADDPGRI')
        ENDIF
      ENDIF

!     ------------------------------------------------------------------


!*       2.  ADD DATA INTO INTEGER PART, UPDATE POINTER.
!            -------------------------------------------

      IF(NPTIN+KLEN-1.LE.NLENINT) THEN
        DO J=1,KLEN
          NINTPG(NPTIN+J-1)=KDATA(J)
        ENDDO
        NPTIN=NPTIN+KLEN
      ELSE
        WRITE(NULOUT,*) ' INTEGER SECTION FOR PSEUDO-GRIB TO SHORT'
        CALL ABOR1('ADDPGRI')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ADDPGRI

