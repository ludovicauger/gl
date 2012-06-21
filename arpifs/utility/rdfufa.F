      SUBROUTINE RDFUFA(KUNTIN,CDPREF,CDFIELD,KDEB,KFIN,KINDEX,
     &                  PFIELDBUF,KLEV,KLVX,KLVBOT,LDABORT,LDALL)


      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVG  
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOTG
      USE YOMLUN   , ONLY : NULOUT       

#ifdef DOC

!**** *RDFUFA*  - Read a gridpoint flux from *FA*

!     Purpose.
!     --------
!           To read a gridpoint flux from a file Arpege/Aladin
!           Mandatory abort or replace missing field by 0.
!           Possible reduction of vector fields by map factor.

!**   Interface.
!     ----------
!        *CALL* *RDFUFA(...)*

!        Explicit arguments : KUNTIN - file unit number
!        ------------------   CDFIELD - field name
!                             KDEB - first latitude to be read from file
!                             KFIN  - last latitude to be read from file
!                             KINDEX  - start index to read from fields in file
!                             PFIELDBUF - output array
!                             KLEV - field level to read
!                             KLVX - number of levels to read
!                             KLVBOT - value of "bottom" level ; -9 if unknown
!                             LDABORT - .TRUE. to abort is field is missing
!                             LDALL - .TRUE. if all levels requested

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
!        Original : 97-12-02 (From SUGRIDADM/SUGRCFU)
!     ------------------------------------------------------------------
#endif

      INTEGER,   INTENT(IN) :: KUNTIN,KDEB,KFIN,KINDEX,KLEV,KLVX,KLVBOT
      CHARACTER, INTENT(IN) :: CDFIELD*(*), CDPREF*(*)
      LOGICAL,   INTENT(IN) :: LDABORT, LDALL

      REAL,      INTENT(OUT):: PFIELDBUF(NGPTOTG)

      REAL ZREALG(NDLON*(NDGLG+2))
      CHARACTER CLPREF*4, CLSEARCH*16

!     ------------------------------------------------------------------

      IF (LDALL) THEN
        IF (KLVX.EQ.1) THEN
!         Single flux
          ILEV=0
          CLPREF=CDPREF
          CLSEARCH=TRIM(CLPREF)//CDFIELD(1:)
        ELSEIF(KLVX.EQ.NFLEVG+1) THEN
!         All half levels
          ILEV=KLEV
          CLPREF='S   '
          WRITE(CLSEARCH,'(''S'',I3.3,A12)') ILEV,CDFIELD(1:12)
        ELSE
          WRITE(NULOUT,'('' ERROR KLVX = '',I3)') KLVX
          CALL ABOR1('RDFUFA : ABOR1 CALLED')
        ENDIF
      ELSE
        IF (KLVX.EQ.1) THEN
!         Bottom flux only
          IF (KLVBOT.GT.0) THEN
            ILEV=KLVBOT
            CLPREF='S   '
            WRITE(CLSEARCH,'(''S'',I3.3,A12)') ILEV,CDFIELD(1:12)
          ELSE
            ILEV=NFLEVG
            CLPREF='SURF'
            WRITE(CLSEARCH,'(A4,A12)') CLPREF,CDFIELD(1:12)
          ENDIF
        ELSEIF(KLVX.EQ.2) THEN
!         Top & bottom fluxes      
          ILEV=KLEV
          IF (ILEV.EQ.0) THEN
            CLPREF='SOMM'
          ELSE
            CLPREF='SURF'
          ENDIF
          WRITE(CLSEARCH,'(A4,A12)') CLPREF,CDFIELD(1:12)
        ELSE
          WRITE(NULOUT,'('' ERROR KLVX = '',I3)') KLVX
          CALL ABOR1('RDFUFA : ABOR1 CALLED')
        ENDIF
      ENDIF
      CALL LFINFO(IREP,KUNTIN,CLSEARCH,ILEN,IPOS)
      IF (ILEN.GT.0) THEN
        CALL FACILE(IREP,KUNTIN,CLPREF,ILEV,CDFIELD,ZREALG,
     &              .FALSE.)
        IROF=1
        INDEX=KINDEX
        DO JGL=KDEB,KFIN
          DO JLON=1,NLOENG(JGL)
            PFIELDBUF(IROF) = ZREALG(INDEX+JLON)
            IROF=IROF+1
          ENDDO
          INDEX=INDEX+NLOENG(JGL)
        ENDDO
        WRITE(NULOUT,'(2X,A,'' READ FROM FILE '')') CLSEARCH  
      ELSEIF(.NOT.LDABORT) THEN
        PFIELDBUF(:)=0.
        WRITE(NULOUT,'(2X,A,'' MISSING FROM FILE => SET TO 0.'')') 
     &        CLSEARCH  
      ELSE
        WRITE(NULOUT,'(2X,A,'' MISSING FROM FILE '')') 
     &        CLSEARCH  
        CALL ABOR1('RDFUFA : ABOR1 CALLED')
      ENDIF


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RDFUFA
