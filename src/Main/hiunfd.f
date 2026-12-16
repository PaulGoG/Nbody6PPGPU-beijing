      SUBROUTINE HIUNFD(JPAIR,NMC,BM1,XM1,VM1,BM2,XM2,VM2,JCM,
     &                  BODYS,RHOS,XNS,PHI,XS,VS,NSWP,ISWP)
*
*
*       Members of a merged hierarchy for output.
*       -----------------------------------------
*
*       While a hierarchy is merged its KS pair JPAIR holds two bodies: the
*       inner system as one body under the name of its first star, and the
*       outer body. The other members are ghosts without mass, and their
*       data stand in the merger tables. This routine goes down the levels
*       and writes mass, position and velocity of every member to the
*       place of the output arrays that carries its name.
*
*       NMC is the name of the c.m. (< 0). MERGE gives -NAME(star 1) and
*       every further level (MERGE2) subtracts 2*NZERO. BM1, XM1, VM1 and
*       BM2, XM2, VM2 are the two bodies of the pair. At a level IM of the
*       table:
*         CM(1), CM(2)  masses of the inner system and of the body that was
*                       the outer one before this level; at the first level
*                       of the two stars of the inner pair;
*         XREL, VREL    their relative state (frozen at the merger);
*         NAMEG         name of the ghost: at the first level star 2, at
*                       the others the body that joined at this level;
*         CM(3), CM(4)  masses of the stars of that body when it is a pair
*                       (at the first level: of the outer body).
*       A body that joined as a pair has its own c.m. entry as the ghost, a
*       hierarchy has a negative name there and is unfolded in turn. At the
*       first level KSREG has exchanged the c.m. of an outer pair with star
*       2: the second place of the pair has the name of that c.m., and the
*       c.m. entry the name of star 2. The two names are listed in ISWP for
*       the caller to exchange while it writes.
*
      INCLUDE 'common6.h'
      COMMON/BINARY/  CM(4,MMAX),XREL(3,MMAX),VREL(3,MMAX),
     &                HM(MMAX),UM(4,MMAX),UMDOT(4,MMAX),TMDIS(MMAX),
     &                NAMEM(MMAX),NAMEG(MMAX),KSTARM(MMAX),IFLAG(MMAX)
      REAL*8  BM1,XM1(3),VM1(3),BM2,XM2(3),VM2(3)
      REAL*4  BODYS(NMAX),RHOS(NMAX),XNS(NMAX),PHI(NMAX),XS(3,NMAX),
     &        VS(3,NMAX)
      INTEGER  ISWP(2,MMAX),JPST(MMAX+1),NMST(MMAX+1)
      REAL*8  BST(2,MMAX+1),XST(3,2,MMAX+1),VST(3,2,MMAX+1)
      REAL*8  B1,B2,X1(3),V1(3),X2(3),V2(3),XA(3),VA(3),UI(4),VI(4),
     &        XR(3),VR(3)
*
*
*       Start with the pair itself; hierarchies that joined are added.
      NST = 1
      JPST(1) = JPAIR
      NMST(1) = NMC
      BST(1,1) = BM1
      BST(2,1) = BM2
      DO 5 K = 1,3
          XST(K,1,1) = XM1(K)
          VST(K,1,1) = VM1(K)
          XST(K,2,1) = XM2(K)
          VST(K,2,1) = VM2(K)
    5 CONTINUE
*
   10 IF (NST.EQ.0) GO TO 100
      JP = JPST(NST)
      NM = NMST(NST)
      B1 = BST(1,NST)
      B2 = BST(2,NST)
      DO 15 K = 1,3
          X1(K) = XST(K,1,NST)
          V1(K) = VST(K,1,NST)
          X2(K) = XST(K,2,NST)
          V2(K) = VST(K,2,NST)
   15 CONTINUE
      NST = NST - 1
      J1 = 2*JP - 1
      J2 = J1 + 1
*
*       Find the merger index and the ghost of the current level.
   20 IM = 0
      DO 22 K = 1,NMERGE
          IF (NAMEM(K).EQ.NM) IM = K
   22 CONTINUE
      JG = 0
      IF (IM.GT.0) THEN
          DO 24 K = 1,NTOT
              IF (NAME(K).EQ.NAMEG(IM).AND.BODY(K).EQ.0.0D0) JG = K
   24     CONTINUE
      END IF
      IF (JG.EQ.0) THEN
          if(rank.eq.0) WRITE (6,25)  TTOT, JP, NM, IM, NMERGE
   25     FORMAT (' WARNING!    HIUNFD    NO MERGER OR GHOST    T JP ',
     &            'NM IM NMERGE ',F12.5,I6,I10,2I5)
*       Write the two bodies as they are.
          CALL HIPUT(J1,JCM,B1,X1,V1,BODYS,RHOS,XNS,PHI,XS,VS)
          CALL HIPUT(J2,JCM,B2,X2,V2,BODYS,RHOS,XNS,PHI,XS,VS)
          GO TO 10
      END IF
*
*       The body to be written to the place of the ghost: the outer one,
*       which joined at this level or, at the first level, is a pair
*       exchanged with star 2; otherwise star 2 itself (set below).
      ZM = CM(1,IM) + CM(2,IM)
      IF (NM.GE.-2*NZERO.AND.JG.LE.N) GO TO 50
*
      CALL HIPUT(JG,JCM,B2,X2,V2,BODYS,RHOS,XNS,PHI,XS,VS)
      IF (JG.GT.N) THEN
*       Place the two bodies of the pair (KS state since the merger; the
*       momentum formula needs a factor 4).
          IPG = JG - N
          DO 30 K = 1,4
              UI(K) = U0(K,IPG)
              VI(K) = UDOT(K,IPG)
   30     CONTINUE
          CALL KSPHYS(UI,VI,XR,VR)
          ZG = CM(3,IM) + CM(4,IM)
          DO 35 K = 1,3
              XA(K) = X2(K) + CM(4,IM)*XR(K)/ZG
              VA(K) = V2(K) + CM(4,IM)*4.0D0*VR(K)/ZG
              X2(K) = X2(K) - CM(3,IM)*XR(K)/ZG
              V2(K) = V2(K) - CM(3,IM)*4.0D0*VR(K)/ZG
   35     CONTINUE
          IF (NAMEG(IM).LT.0) THEN
*       The pair is a hierarchy itself: unfold it later.
              NST = NST + 1
              JPST(NST) = IPG
              NMST(NST) = NAMEG(IM)
              BST(1,NST) = CM(3,IM)
              BST(2,NST) = CM(4,IM)
              DO 40 K = 1,3
                  XST(K,1,NST) = XA(K)
                  VST(K,1,NST) = VA(K)
                  XST(K,2,NST) = X2(K)
                  VST(K,2,NST) = V2(K)
   40         CONTINUE
          ELSE
              CALL HIPUT(2*IPG-1,JCM,CM(3,IM),XA,VA,BODYS,RHOS,XNS,PHI,
     &                                                        XS,VS)
              CALL HIPUT(2*IPG,JCM,CM(4,IM),X2,V2,BODYS,RHOS,XNS,PHI,
     &                                                        XS,VS)
          END IF
      END IF
*
*       Resolve the inner system into its two bodies.
   50 DO 55 K = 1,3
          XA(K) = X1(K) - CM(1,IM)*XREL(K,IM)/ZM
          VA(K) = V1(K) - CM(1,IM)*VREL(K,IM)/ZM
          X1(K) = X1(K) + CM(2,IM)*XREL(K,IM)/ZM
          V1(K) = V1(K) + CM(2,IM)*VREL(K,IM)/ZM
   55 CONTINUE
*
      IF (NM.LT.-2*NZERO) THEN
*       The second one was the outer body one level below: go on there.
          B1 = CM(1,IM)
          B2 = CM(2,IM)
          DO 60 K = 1,3
              X2(K) = XA(K)
              V2(K) = VA(K)
   60     CONTINUE
          NM = NM + 2*NZERO
          GO TO 20
      END IF
*
*       First level: the two stars of the inner pair.
      CALL HIPUT(J1,JCM,CM(1,IM),X1,V1,BODYS,RHOS,XNS,PHI,XS,VS)
      IF (JG.LE.N) THEN
          CALL HIPUT(JG,JCM,CM(2,IM),XA,VA,BODYS,RHOS,XNS,PHI,XS,VS)
          CALL HIPUT(J2,JCM,B2,X2,V2,BODYS,RHOS,XNS,PHI,XS,VS)
      ELSE
          CALL HIPUT(J2,JCM,CM(2,IM),XA,VA,BODYS,RHOS,XNS,PHI,XS,VS)
          NSWP = NSWP + 1
          ISWP(1,NSWP) = J2
          ISWP(2,NSWP) = JG
      END IF
      GO TO 10
*
  100 RETURN
*
      END
*
*
      SUBROUTINE HIPUT(J,JCM,B,XX,VV,BODYS,RHOS,XNS,PHI,XS,VS)
*
*
*       One body into the output arrays.
*       --------------------------------
*
*       Density and potential are those of the c.m. body JCM.
*
      INCLUDE 'common6.h'
      REAL*8  B,XX(3),VV(3)
      REAL*4  BODYS(NMAX),RHOS(NMAX),XNS(NMAX),PHI(NMAX),XS(3,NMAX),
     &        VS(3,NMAX)
*
*
      BODYS(J) = REAL(B)
      RHOS(J) = RHOS(JCM)
      XNS(J) = XNS(JCM)
      PHI(J) = PHI(JCM)
      DO 10 K = 1,3
          XS(K,J) = REAL(XX(K))
          VS(K,J) = REAL(VV(K))
   10 CONTINUE
*
      RETURN
*
      END
