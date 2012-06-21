        FUNCTION media(a,n)
        integer n,i
        real  a(n),media

        media = 0.d0
        do i = 1,n
                media = media + a(i)
        enddo
        media = media/real(n)

        return
        end
