      SUBROUTINE RDGPFA(KUNTIN,CDFIELD,KDEB2,KFIN,KINDEX,PFIELDBUF,
     &                  K1,K2,KPTR,CDFILE,CDGROUP,LDABORT)


      USE YOMDIM   , ONLY : NDGLG    ,NDLON
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOTG
      USE YOMLUN   , ONLY : NULOUT       

#ifdef DOC

!**** *RDGPFA*  - Read a gridpoint fields from *FA*

!     Purpose.
!     --------
!           To read a gridpoint field from a file Arpege/Aladin
!           Mandatory abort or replace missing field by 0.

!**   Interface.
!     ----------
!        *CALL* *RDGPFA(...)*

!        Explicit arguments : KUNTIN - file unit number
!        ------------------   CDFIELD - field name
!                             KDEB2 - first latitude to be read from file
!                             KFIN  - last latitude to be read from file
!                             KINDEX  - start index to read from fields in file
!                             PFIELDBUF - output array
!                             K1 - first index (for prints)
!                             K2 - second index (for prints)
!                             K2=0 if size(shape(generic group))=1
!                             KPTR - pointer in model buffer (for prints)
!                             CDFILE - file stamp (for prints)
!                             CDGROUP - field group name (for prints)
!                             LDABORT - .TRUE. to abort is file is missing

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     FACILE - read ARPEGE file
!     ----------    


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 97-12-02 (From SUGRIDADM)
!     ------------------------------------------------------------------
#endif

      INTEGER,   INTENT(IN) :: KUNTIN,KDEB2,KFIN,KINDEX,K1,K2,KPTR
      CHARACTER, INTENT(IN) :: CDFIELD*(*), CDFILE*(*), CDGROUP*(*)
      LOGICAL,   INTENT(IN) :: LDABORT

      REAL,      INTENT(OUT):: PFIELDBUF(NGPTOTG)

      REAL ZREALG(NDLON*(NDGLG+2))

!     ------------------------------------------------------------------

      CALL LFINFO(IREP,KUNTIN,CDFIELD,ILEN,IPOS)
      IF (ILEN.GT.0) THEN
        CALL FACILE(IREP,KUNTIN,CDFIELD(1:4),1,CDFIELD(5:),ZREALG,
     &              .FALSE.)
        IROF=1
        INDEX=KINDEX
        DO JGL=KDEB2,KFIN
          DO JLON=1,NLOENG(JGL)
            PFIELDBUF(IROF) = ZREALG(INDEX+JLON)
            IROF=IROF+1
          ENDDO
          INDEX=INDEX+NLOENG(JGL)
        ENDDO
        IF (K2.EQ.0) THEN
!         size(shape(generic group))=1
          WRITE(NULOUT,'(2X,A,'' READ FROM '',A,'' FILE INTO '',
     &          A,1X,I2.2,1X,I3.3)') 
     &          CDFIELD,CDFILE,CDGROUP,K1,KPTR
        ELSE
!         size(shape(generic group))=2
          WRITE(NULOUT,'(2X,A,'' READ FROM '',A,'' FILE INTO '',
     &          A,1X,I2.2,1X,I2.2,1X,I3.3)')
     &          CDFIELD,CDFILE,CDGROUP,K1,K2,KPTR
        ENDIF            
      ELSEIF(.NOT.LDABORT) THEN
        PFIELDBUF(:)=0.
        IF (K2.EQ.0) THEN
!         size(shape(generic group))=1
          WRITE(NULOUT,'(2X,A,'' MISSING FROM '',A,
     &          '' FILE => SET TO 0. INTO '',
     &          A,1X,I2.2,1X,I3.3)') 
     &          CDFIELD,CDFILE,CDGROUP,K1,KPTR
        ELSE
!         size(shape(generic group))=2
          WRITE(NULOUT,'(2X,A,'' MISSING FROM '',A,
     &          '' FILE => SET TO 0. INTO '',
     &          A,1X,I2.2,1X,I2.2,1X,I3.3)') 
     &          CDFIELD,CDFILE,CDGROUP,K1,K2,KPTR
        ENDIF            
      ELSE
        WRITE(NULOUT,'(2X,A,'' MISSING FROM '',A,'' FILE '')') 
     &          CDFIELD,CDFILE
        CALL ABOR1('RDGPFA : ABOR1 CALLED')
      ENDIF


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RDGPFA
