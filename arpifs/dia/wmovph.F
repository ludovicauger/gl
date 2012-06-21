      SUBROUTINE WMOVPH

!**** *WMOVPH* -

!     Purpose.
!     --------
!     Movies of physical fields

!**   Interface.
!     ----------
!        *CALL* *WMOVPH*

!        Explicit arguments :     none
!        --------------------


!     Method.
!     -------
!        See documentation



!     Author.
!     -------
!        Yves Bouteloup  *METEO-FRANCE*   (like WMOVIE)

!     Modifications.
!     --------------
!        Original : 93-04-01
!        Modified : 97-08-06 P. Lamboley format 4.2
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
      USE YOMCT0   , ONLY : LELAM
      USE YOMDIM   , ONLY : NDGLG    ,NDGUNG   ,NDGUXG   ,NDLUNG   ,
     &            NDLUXG
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : TSTEP
      USE YOMWM    , ONLY : FTHSOR
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOTG

      IMPLICIT LOGICAL (L)
      CHARACTER CLCOMM *30
      INTEGER ILEV,ISEC,JI,JJ
      INTEGER(2) ISHORT(NGPTOTG)
      REAL ZTIME

      INQUIRE (NPPPSH,OPENED=LLOPEN)
      IF (.NOT.LLOPEN) CALL WMOVIEH

!     Write out comments
      CLCOMM='RAYONNEMENT SORTANT'
      ISEC=NSTEP*TSTEP
      ZTIME=REAL(NSTEP)*TSTEP/3600.
      WRITE (NULOUT,100) CLCOMM,ZTIME,ISEC
100   FORMAT ('WMOVIE : WRITING ',A,'. TIME=',F6.2,' (',I8,'s).' )


      ILEV=0
      ZEPS=EPSILON(1.)*100.
      IBITS=16
      ICOMPRESS=0
      IF (.NOT.LELAM) THEN
        ZMIN=FTHSOR(1,1)
        ZMAX=ZMIN
        DO JGL=1,NDGLG
          ZMIN=MIN(ZMIN,MINVAL(FTHSOR(1:NLOENG(JGL),JGL))) 
          ZMAX=MAX(ZMAX,MAXVAL(FTHSOR(1:NLOENG(JGL),JGL))) 
        ENDDO
        IF (ZMAX-ZMIN.LT.ZEPS) THEN
          ZRA=1.
        ELSE
          ZRA=65534./(ZMAX-ZMIN)
        ENDIF
        ZRB=-ZRA*(ZMAX+ZMIN)*0.5
        IROF=1
        DO JGL=1,NDGLG
          DO JLON=1,NLOENG(JGL)
            ISHORT(IROF)=NINT(ZRA*FTHSOR(JLON,JGL)+ZRB)
            IROF=IROF+1
          ENDDO
        ENDDO
        WRITE (NPPPSH) NSTEP,TSTEP,ILEV,CLCOMM,IBITS,ICOMPRESS,ZRA,ZRB
        WRITE (NPPPSH) (ISHORT(JI),JI=1,NGPTOTG)
      ELSE
        ZMIN=FTHSOR(NDLUNG,NDGUNG)
        ZMAX=ZMIN
        DO JGL=NDGUNG,NDGUXG
          ZMIN=MIN(ZMIN,MINVAL(FTHSOR(NDLUNG:NDLUXG,JGL)))
          ZMAX=MAX(ZMAX,MAXVAL(FTHSOR(NDLUNG:NDLUXG,JGL))) 
        ENDDO
        IF (ZMAX-ZMIN.LT.ZEPS) THEN
          ZRA=1.
        ELSE
          ZRA=65534./(ZMAX-ZMIN)
        ENDIF
        ZRB=-ZRA*(ZMAX+ZMIN)*0.5
        IROF=1
        DO JGL=NDGUNG,NDGUXG
          DO JLON=NDLUNG,NDLUXG
            ISHORT(IROF)=NINT(ZRA*FTHSOR(JLON,JGL)+ZRB)
            IROF=IROF+1
          ENDDO
        ENDDO
        WRITE (NPPPSH) NSTEP,TSTEP,ILEV,CLCOMM,IBITS,ICOMPRESS,ZRA,ZRB
        WRITE (NPPPSH) (ISHORT(JI),JI=1,(NDGUXG-NDGUNG+1)*
     &                                  (NDLUXG-NDLUNG+1))
      ENDIF 
      RETURN
      END SUBROUTINE WMOVPH
