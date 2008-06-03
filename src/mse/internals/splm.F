C     ###### spl f77
      subroutine splM(nd,nord,M)

      if(nd.eq.1)then
         M=nord
      else if(nd.eq.2)then
         M=nord*(nord+1)/2
      else if(nd.eq.3)then
         M=nord*(nord+1)*(nord+2)/6
      else if(nd.eq.4)then
         M=nord*(nord+1)*(nord+2)*(nord+3)/24
      endif

      return
      end
