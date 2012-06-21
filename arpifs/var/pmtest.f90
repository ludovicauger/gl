      SUBROUTINE PMTEST(KT,KLON,KGL)

!      *PMTEST*  - Some test on PMOPTL and PMOPAD 
!                  (Test mode of Local Predictability Model)


!     Purpose.
!     --------
!                 - Test linearity of PMOPTL    
!                 - Test that PMOAD is the adjoint of PMOTL

!     Interface.
!     ----------
!        *CALL* *PMTEST(KT,KLON,KGL)*

!        Explicit arguments :   KT         : Time coordinate       (input)
!        --------------------   KLON KGL   : Space coordinate      (input)



!        Implicit arguments :
!        --------------------



!     Method.
!     -------
!        See documentation

!     Externals.         PMRTRA  : Read trajectory
!     ----------         PMOP    :
!                        PMOPTL  :
!                        PMOPAD  :


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-09-30
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NFLEV
      USE YOMPM3A  , ONLY : MPARAM
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)


      REAL ZH(0:NDLSM,1,NDGSA:NDGEN)
      REAL ZPHYS(NDLON,NDGL)
      REAL ZTF(0:NFLEV),ZDTF(0:NFLEV),ZDTF2(0:NFLEV)
      REAL ZTEPS(0:NFLEV),ZTG(0:NFLEV),ZQ(NFLEV)
      INTEGER KLON,KGL

      WRITE(NULOUT,*) '   '
      WRITE(NULOUT,*)
     & '  PMTEST   1 -----> Test linearity of PMOPTL    '
      WRITE(NULOUT,*)
     & '           2 -----> Test that PMOPAD is the adjoint of PMOPTL'
      WRITE(NULOUT,*) '   '
      IF (MPARAM.EQ.129) THEN
        WRITE(NULOUT,*) ' Parameter : ',MPARAM, '  (Geopotentiel !) '
      ELSEIF (MPARAM.EQ.130) THEN
        WRITE(NULOUT,*) ' Parameter : ',MPARAM, '  (Temperature !) '
      ELSE
        WRITE(0,*) 'MPARAM Improper : ',MPARAM
        STOP
      ENDIF
      WRITE(NULOUT,*) '  '         

!     Read trajectory

      PREF=50000.
      CALL PMRTRA(KT,KLON,KGL,ZOROG,PSOL,ZTF,ZTG,ZQ)

!     Test tangent linear


      WRITE(NULOUT,*) 'PMTEST : Test linearity '
      WRITE(NULOUT,*) '   '

      CALL PMOP(PREF,PSOL,ZT,ZTF)
      ZEPS=1./10000.
      DO JTEST=1,6
        ZDPSOL=PSOL*ZEPS
        ZPSOL=PSOL+ZDPSOL
        DO JLEV=0,NFLEV
          ZDTF(JLEV)=ZTF(JLEV)*ZEPS
          ZDTF2(JLEV)=ZTF(JLEV)+ZDTF(JLEV)
        ENDDO
        CALL PMOP(PREF,ZPSOL,ZZT,ZDTF2)
        CALL PMOPTL(PREF,ZDPSOL,ZDTPP,ZDTF,PSOL,ZTF)
        WRITE(NULOUT,1000) ZEPS,(ZZT-ZT)/ZDTPP
 1000   FORMAT('Eps = ',F7.4,' ===> ',
     &   ' PMOP(X+Eps) - PMOP(X) / PMOPTL(Eps) = ',F17.15)     
        ZEPS=ZEPS*10.
      ENDDO
      WRITE(NULOUT,*) '   ' 
      WRITE(NULOUT,*) '   '

!     Test of the adjoint

      ZDPSOL=PSOL/1000.
      DO JLEV=0,NFLEV
        ZDTF(JLEV)=ZTF(JLEV)/1000.
      ENDDO

      CALL PMOPTL(PREF,ZDPSOL,ZDTPP,ZDTF,PSOL,ZTF)
      DO JLEV=0,NFLEV
        ZDTF2(JLEV)=0.
      ENDDO
      ZDTPP2=2.
      ZRES1=ZDTPP*ZDTPP2
      ZDPSOL2=0.
      CALL PMOPAD(PREF,ZDPSOL2,ZDTPP2,ZDTF2,PSOL,ZTF)
      ZRES2=0.
      DO JLEV=1,NFLEV
        ZRES2=ZRES2+ZDTF(JLEV)*ZDTF2(JLEV)
      ENDDO

      WRITE(NULOUT,*) 'PMTEST : Test of the adjoint '
      WRITE(NULOUT,*) '   '
      WRITE(NULOUT,*) '         < PMOPTL(DX) , T0 > = ',ZRES1
      WRITE(NULOUT,*) '         < DX , PMOPAD(T0) > = '
     & ,ZRES2+ZDPSOL2*ZDPSOL
      WRITE(NULOUT,*) '   '

      RETURN
      END SUBROUTINE PMTEST
