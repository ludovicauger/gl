        SUBROUTINE COLLOCATION_ERROR (ixws,ixtheta,ixdir,npol,asigma)
c       call NSCAT1_TRIPLET_APPROX (ixws_old,ixtheta,ixdir,npol,asigma)

c       'aprox' means finding the triplet corresponding to a wind speed, using the bias
c       term and not taking in account the wind direction. For that, we calculate the
c       sigma0 as 1/4*(sigmaU+sigmaD+2*sigmaC) (which is in fact A0)

c       NSCAT1 table related
        USE QTABDATA

c       VARIABLE DECLARATION

        implicit none

c       input...........................
        integer ixws,ixtheta,ixdir,npol

c       output...........................................
        real  asigma


c       local...............................................
        real, dimension(2,4) :: atriplet
        real  media

        SELECT CASE (ixws)
          CASE(1,2,3)
                atriplet(1,3) = Table(ixws+2,ixdir,ixtheta,npol)-
     &           Table(ixws,ixdir,ixtheta,npol)
                atriplet(2,3) = Table(ixws+2,ixdir,ixtheta+1,npol)-
     &           Table(ixws,ixdir,ixtheta+1,npol)
                atriplet(1,4) = Table(ixws+3,ixdir,ixtheta,npol)-
     &           Table(ixws,ixdir,ixtheta,npol)
                atriplet(2,4) = Table(ixws+3,ixdir,ixtheta+1,npol)-
     &           Table(ixws,ixdir,ixtheta+1,npol)
                asigma = media(atriplet(1,3),4)
          CASE(248,249,250)
                atriplet(1,1) = Table(ixws-3,ixdir,ixtheta,npol)-
     &           Table(ixws,ixdir,ixtheta,npol)
                atriplet(2,1) = Table(ixws-3,ixdir,ixtheta+1,npol)-
     &           Table(ixws,ixdir,ixtheta+1,npol)
                atriplet(1,2) = Table(ixws-2,ixdir,ixtheta,npol)-
     &           Table(ixws,ixdir,ixtheta,npol)
                atriplet(2,2) = Table(ixws-2,ixdir,ixtheta+1,npol)-
     &           Table(ixws,ixdir,ixtheta+1,npol)
                asigma = media(atriplet(1,1),4)
          CASE DEFAULT
                atriplet(1,1) = Table(ixws-3,ixdir,ixtheta,npol)-
     &           Table(ixws,ixdir,ixtheta,npol)
                atriplet(2,1) = Table(ixws-3,ixdir,ixtheta+1,npol)-
     &           Table(ixws,ixdir,ixtheta+1,npol)
                atriplet(1,2) = Table(ixws-2,ixdir,ixtheta,npol)-
     &           Table(ixws,ixdir,ixtheta,npol)
                atriplet(2,2) = Table(ixws-2,ixdir,ixtheta+1,npol)-
     &           Table(ixws,ixdir,ixtheta+1,npol)
                atriplet(1,3) = Table(ixws+2,ixdir,ixtheta,npol)-
     &           Table(ixws,ixdir,ixtheta,npol)
                atriplet(2,3) = Table(ixws+2,ixdir,ixtheta+1,npol)-
     &           Table(ixws,ixdir,ixtheta+1,npol)
                atriplet(1,4) = Table(ixws+3,ixdir,ixtheta,npol)-
     &           Table(ixws,ixdir,ixtheta,npol)
                atriplet(2,4) = Table(ixws+3,ixdir,ixtheta+1,npol)-
     &           Table(ixws,ixdir,ixtheta+1,npol)
                asigma = media(atriplet,8)
        END SELECT

        return
        end
