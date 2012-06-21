      SUBROUTINE ADDPGR(CDRECNM,KBLOCK,PDATA,KLEN)

!**** *ADDPGR*  - DDH output : add data to real block for pseudogrib

!     Purpose.
!     --------
!     To prepare for output of DDH in pseudo grib format. Adds data
!     to real part and a record name to the character part.

!**   Interface.
!     ----------
!        *CALL* *ADDPGR(..)*

!        Explicit arguments :     CDRECNM - record name
!        --------------------     KBLOCK  - block number
!                                 PDATA   - data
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
      USE YOMPGO   , ONLY : NPTCH    ,NPTRE    ,NPTIND   ,NLENNAM  ,
     &            NLENRBL2 ,NLENREA  ,NLENIND  ,NLENCHA
      USE YOMPGOM  , ONLY : CHAPG    ,REAPG    ,NINDPG

      IMPLICIT LOGICAL(L)
      CHARACTER CDRECNM*(*)
      REAL PDATA(KLEN)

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
          CALL ABOR1('ADDPGR')
        ENDIF

        IF(NPTIND+2.LE.NLENIND) THEN
          NPTIND=NPTIND+1
          NINDPG(NPTIND)=NPTRE
          NPTIND=NPTIND+1
          NINDPG(NPTIND)=KLEN
        ELSE
          WRITE(NULOUT,*)' INDEX SECTION FOR PSEUDO-GRIB TO SHORT'
          CALL ABOR1('ADDPGR')
        ENDIF
      ENDIF

!     ------------------------------------------------------------------


!*       2.  ADD DATA INTO REAL PART, UPDATE POINTER.
!            ----------------------------------------

      IF(NPTRE+KLEN-1.LE.NLENREA) THEN
        DO J=1,KLEN
          REAPG(NPTRE+J-1)=PDATA(J)
        ENDDO
        NPTRE=NPTRE+KLEN
      ELSE
        WRITE(NULOUT,*) ' REAL SECTION FOR PSEUDO-GRIB TO SHORT'
        CALL ABOR1('ADDPGR')
      ENDIF

!     ------------------------------------------------------------------

!*       3.  ADD UP LENTGTHS FOR BLOCK 2
!            (THIS BLOCK IS ASSUMED TO BE THE SAME LENGTH AS ALL
!             THE FOLLOWING ONES AND THE FIRST ONE EXCEPT FOR
!             HEADER RECORDS)
!            ---------------------------------------------------

      IF(KBLOCK.EQ.2) THEN
        NLENRBL2=NLENRBL2+KLEN
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ADDPGR

