        SUBROUTINE VAR_COL(vel,theta,n,az,varcol)

c       NSCAT1 table related
        USE QTABDATA

        real  vel
        real, dimension(4) :: theta, az
        integer,dimension(4) :: n
        real, dimension(4) :: varcol

        integer ixws,ixws1,ixws2,ixtheta,ixdir,ixws_aux1,ixws_aux2
        real  dir
        real, dimension(4) :: tripaux,tripaux1,tripaux2
        real, dimension(4) :: triplet,triplet1,triplet2
        real, dimension(4) :: atriplet_col
        real  atriplet1,atriplet2
        integer,dimension(4) :: npol
        real  media
        real  av

        av = 0.5

c       vel indexes
        ixws = nint( (vel - WsMin )/ WsStep ) + 1
        ixws = min(max(1,ixws),nWsStep)
        ixws_aux1 = nint( (vel-av- WsMin )/ WsStep ) + 1
        ixws1 = min(max(1,ixws_aux1),nWsStep)
        ixws_aux2 = nint( (vel+av- WsMin )/ WsStep ) + 1
        ixws2 = min(max(1,ixws_aux2),nWsStep)

c       polarisation indexes
        npol(1) = 2
        npol(2) = 1
        npol(3) = 2
        npol(4) = 1

c       triplet corresponding to v=vel

        do ibeam = 1,4
          ixtheta = nint(  (theta(ibeam) - ThetaMin)/ThetaStep ) + 1
          ixtheta = min(max(1,ixtheta),nThetaStep)
          do idirav = 1,4
                dir = amod( ((idirav-1)*90.-az(ibeam)) + 36180. , 
     &           360. ) - 180.
                ixdir = nint( ( dir - WdMin )/WdStep ) + 1
                tripaux(idirav) = Table(ixws,ixdir,ixtheta,npol(ibeam))
                tripaux1(idirav) = Table(ixws1,ixdir,ixtheta,
     &           npol(ibeam))
                tripaux2(idirav) = Table(ixws2,ixdir,ixtheta,
     &           npol(ibeam))
          enddo
          triplet(ibeam) = media(tripaux,4)
          triplet1(ibeam) = media(tripaux1,4)
          triplet2(ibeam) = media(tripaux2,4)

c.........collocaton error
      if(ixws_aux1.lt.1)atriplet_col(ibeam) = triplet2(ibeam) - 
     & triplet(ibeam)
          if(ixws_aux2.gt.nWsStep)atriplet_col(ibeam) = 
     &     triplet(ibeam) - triplet1(ibeam)
          if(ixws_aux1.ge.1.and.ixws_aux2.le.nWsStep)then
                atriplet1 = triplet(ibeam) - triplet1(ibeam)
                atriplet2 = triplet2(ibeam) - triplet(ibeam)
                atriplet_col(ibeam) = ( atriplet1 + atriplet2 )/2.d0
          endif
          varcol(ibeam) =atriplet_col(ibeam)*atriplet_col(ibeam)
        enddo


        return

        end
