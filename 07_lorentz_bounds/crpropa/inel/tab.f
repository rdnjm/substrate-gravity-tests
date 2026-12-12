      program tab
      implicit none
      integer iq,iw,nq,nw
      real*8 q2,w2,w,F1n,F2n,F1p,F2p,F1c,R,st,sl,nu,x,am,wth,s,lq
      parameter (nq=141, nw=401)
      am=0.9383d0
c     reference test (header of F1F209.f): q2,w2,x,f2n,f2p,f1p
      open(10,file='cb_test.txt')
      do iq=1,2
        q2=1.0d0*iq
        do iw=1,5
          w2=1.d0+0.5d0*iw
          nu=(w2-am**2+q2)/2.d0/am
          x=q2/2.d0/am/nu
          call F1F2IN09(0.D0,1.D0,q2,w2,F1n,F2n)
          call F1F2IN09(1.D0,1.D0,q2,w2,F1p,F2p)
          write(10,'(6f8.4)') q2,w2,x,f2n,f2p,f1p
        enddo
      enddo
      close(10)
      open(11,file='cb_table.txt')
      wth=0.93827d0+0.13957d0+1.d-4
      do iq=1,nq
        lq=-4.d0+5.d0*(iq-1)/(nq-1.d0)
        q2=10.d0**lq
        do iw=1,nw
          s=(iw-1)/(nw-1.d0)
          w=wth+(3.2d0-wth)*s*s
          w2=w*w
          call F1F2IN09(1.D0,1.D0,q2,w2,F1p,F2p)
          call F1F2IN09(0.D0,1.D0,q2,w2,F1n,F2n)
          call christy507(w2,q2,F1c,R,st,sl)
          write(11,'(9es16.8)') q2,w,F1p,F2p,F1n,F2n,F1c,R,st
        enddo
      enddo
      close(11)
      end
