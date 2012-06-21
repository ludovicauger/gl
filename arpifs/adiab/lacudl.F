      SUBROUTINE LACUDL(KPROMA,KGLN,KGLX,KFLDX,KSTABUF,KLOEN,KDLON
     &                 ,PCUDWL,PU,PDU)

#ifdef DOC

!      Purpose.
!      --------
!               Semi-LAgrangian scheme: computation of zonal derivatives
!                    for CUD-5 interpolations.

!      Group: adiab
!      ------

!**   Interface.
!     ----------
!       *CALL*  *LACUDL(...)

!    Explicit arguments
!    -------------------
!        INPUT:

!          KPROMA  - horizontal dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDX   - number of fields to be computed .
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMA arrays.
!          KLOEN   - for a latitude IGL, KLOEN(IGL) is the number of points.
!          KDLON   - odd integer >= max[jgl=KGL1 to KGL2](KLOEN(jgl)).
!          PCUDWL  - weights to compute zonal derivatives.
!          PU      - input fields.

!        OUTPUT:

!          PDU     - zonal derivatives of PU.

!     Implicit arguments :
!     --------------------
!          None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by CPG or CPG2

!     Reference.
!     ----------

!    Author.
!    -------
!        M. TOLSTYKH
!        Original : 05-94

!     Modifications.
!     --------------
!        K. YESSAD (JAN 1995): strong optimisation (put all
!          pre-computable weights in the set-up routines SUCUD+SUCUDL).
!        K. YESSAD (JUL 1995):
!           - DO loops rewitten according to F90 norms.
!           - Additional optimisation assuming that the array PCUDWL is
!             antisymmetric (PCUDWL(-i)=-PCUDWL(i)).
!        M. TOLSTYKH (10/96) : change the order of sum for security
!                              on 32bit workstations

!     ------------------------------------------------------------------
#endif

!     INPUT:
      INTEGER KSTABUF(KGLN:KGLX)
      INTEGER KLOEN(KGLN:KGLX)
      REAL PCUDWL(-7:7)
      REAL PU(KPROMA,KFLDX)
!     OUTPUT:
      REAL PDU(KPROMA,KFLDX)
!     LOCAL
      REAL ZU(-6:KDLON+7,KFLDX)
      REAL ZDU(-6:KDLON+7,KFLDX)

!     ------------------------------------------------------------------

      DO JGL = KGLN, KGLX

        ISTABUF=KSTABUF(JGL)
        ILOEN=KLOEN(JGL)

        DO JF=1,KFLDX
          DO JLON=1,ILOEN
            ZU(JLON,JF)=PU(ISTABUF+JLON,JF)
          ENDDO
        ENDDO

        DO JLON=-6,0
          DO JF=1,KFLDX
            ZU(JLON,JF)=ZU(JLON+ILOEN,JF)
          ENDDO
        ENDDO

        DO JLON=ILOEN+1,ILOEN+7
          DO JF=1,KFLDX
            ZU(JLON,JF)=ZU(JLON-ILOEN,JF)
          ENDDO
        ENDDO

        DO JF=1,KFLDX
          DO JLON=1,ILOEN
            ZDU(JLON,JF)=PCUDWL( 7)*(ZU(JLON+7,JF)-ZU(JLON-7,JF))
     &                  +PCUDWL( 6)*(ZU(JLON+6,JF)-ZU(JLON-6,JF))
     &                  +PCUDWL( 5)*(ZU(JLON+5,JF)-ZU(JLON-5,JF))
     &                  +PCUDWL( 4)*(ZU(JLON+4,JF)-ZU(JLON-4,JF))
     &                  +PCUDWL( 3)*(ZU(JLON+3,JF)-ZU(JLON-3,JF))
     &                  +PCUDWL( 2)*(ZU(JLON+2,JF)-ZU(JLON-2,JF))
     &                  +PCUDWL( 1)*(ZU(JLON+1,JF)-ZU(JLON-1,JF))
          ENDDO
        ENDDO

        DO JF=1,KFLDX
          DO JLON=1,ILOEN
            PDU(ISTABUF+JLON,JF)=ZDU(JLON,JF)
          ENDDO
        ENDDO

      ENDDO

! ---------------------------------------------------------------

      RETURN
      END SUBROUTINE LACUDL


