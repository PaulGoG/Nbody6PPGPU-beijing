      SUBROUTINE CHTERM(ISUB)
*
*
*       Termination of chain system.
*       ----------------------------
*
      INCLUDE 'common6.h'
      PARAMETER  (NMX=10,NMX2=2*NMX,NMX3=3*NMX,NMX4=4*NMX,
     &            NMX8=8*NMX,NMXm=NMX*(NMX-1)/2)
      REAL*8  M,MASS,MC,MIJ,MKK,R2(NMX,NMX),ANG(3)
      INTEGER  IJ(NMX),NAMEJ(6),NAMLC(LMAX)
      COMMON/CHAIN1/  XCH(NMX3),VCH(NMX3),M(NMX),
     &                ZZ(NMX3),WC(NMX3),MC(NMX),
     &                XI(NMX3),PI(NMX3),MASS,RINV(NMXm),RSUM,MKK(NMX),
     &                MIJ(NMX,NMX),TKK(NMX),TK1(NMX),INAME(NMX),NN
      COMMON/CHAINC/  XC(3,NCMAX),UC(3,NCMAX),BODYC(NCMAX),ICH,
     &                LISTC(LMAX)
      COMMON/CHREG/  TIMEC,TMAX,RMAXC,CM(10),NAMEC(6),NSTEP1,KZ27,KZ30
      COMMON/CLUMP/   BODYS(NCMAX,5),T0S(5),TS(5),STEPS(5),RMAXS(5),
     &                NAMES(NCMAX,5),ISYS(5)
      COMMON/CCOLL2/  QK(NMX4),PK(NMX4),RIK(NMX,NMX),SIZE(NMX),VSTAR1,
     &                ECOLL1,RCOLL,QPERI,ISTAR(NMX),ICOLL,ISYNC,NDISS1
      COMMON/INCOND/  X4(3,NMX),XDOT4(3,NMX)
      COMMON/ECHAIN/  ECH
      COMMON/KSAVE/  K1,K2
*
*
*       Decide between standard termination or collision (ISUB > 0 or < 0).
      IF (ISUB.NE.0) THEN
          ITERM = ISUB
          ISUB = IABS(ISUB)
      END IF
*
*       Prepare KS regularization(s) and direct integration of other bodies.
      CALL R2SORT(IJ,R2)
*       Save dominant pair (note change from MIN(R2) to M/R2; SJA 08/2009).
      I1 = IJ(1)
      I2 = IJ(2)
      I3 = IJ(3)
      I5 = 0
      I6 = 0
      IF (NCH.EQ.2) I3 = I2
      IF (NCH.LE.3) THEN
          I4 = I3
          I5 = I3
          R2(I2,I4) = R2(I2,I3)
          R2(I3,I4) = 0.0
      ELSE IF (NCH.EQ.4) THEN
          I4 = IJ(4)
      ELSE IF (NCH.GT.4) THEN
*       Determine indices for second closest pair.
          RX1 = 1.0
          RX0 = R2(I1,I2)
          DO 2 J1 = 1,NCH
*       Avoid choosing close pair I1-I2.
              IF (J1.EQ.I1.OR.J1.EQ.I2) GO TO 2
              DO 1 J2 = J1+1,NCH
                  IF (J2.EQ.I1.OR.J2.EQ.I2) GO TO 1
                  IF (R2(J1,J2).LT.RX1.AND.R2(J1,J2).GT.RX0) THEN
                      RX1 = R2(J1,J2)
                      I3 = J1
                      I4 = J2
                  END IF
    1         CONTINUE
    2     CONTINUE
*       Identify remaining single particle(s) by exclusion.
          DO 3 I = 1,NCH
              IF (I.EQ.I1.OR.I.EQ.I2.OR.I.EQ.I3.OR.I.EQ.I4) GO TO 3
              IF (I5.EQ.0) THEN
                  I5 = I
              ELSE 
                  I6 = I
              END IF
    3     CONTINUE
      END IF
      IF (I5.EQ.0) I5 = I4
      IF (I6.EQ.0) I6 = I4
*
      IF (rank.eq.0.and.KZ(30).GT.1) THEN
          WRITE(6,4)(NAMEC(K),K=1,4),(M(K),K=1,4),
     &    SQRT(R2(I1,I2)), SQRT(R2(I1,I3)), SQRT(R2(I2,I3)),
     &    SQRT(R2(I2,I4)), SQRT(R2(I3,I4)), (M(K)*ZMBAR,K=1,4)
    4     FORMAT (' CHTERM: NAMEC ',4I10,' M1-4 ',1P,4E15.7,
     &    '  RIJ[NB] (1-2 1-3 2-3 2-4 3-4) ',5E15.7,
     &    ' M[*] ',4E15.7)
          call flush(6)
      END IF
*
*       Member names in their own array: with six members the index of
*       the sixth, written to JLIST(6) below, overwrote the first name in
*       JLIST(6), after which the c.m. body was not found and the first
*       member's index was stale (members placed about the origin at rest).
      NAMEJ(1) = NAMEC(I1)
      NAMEJ(2) = NAMEC(I2)
      NAMEJ(3) = NAMEC(I3)
      NAMEJ(4) = NAMEC(I4)
      NAMEJ(5) = NAMEC(I5)
      NAMEJ(6) = 0
      IF (NCH.EQ.6) NAMEJ(6) = NAMEC(I6)
*
*       Specify chain phase indicator and restore original name to c.m. body.
      IPHASE = 8
      NAME(ICH) = NAME0
*
*       Identify current global indices by searching all particles.
      ICM = 0
      DO 10 J = IFIRST,NTOT
          DO 5 L = 1,NCH
              IF (NAME(J).EQ.NAMEJ(L)) THEN
                  JLIST(L) = J
                  IF (BODY(J).GT.0.0D0) ICM = J
              END IF
    5     CONTINUE
   10 CONTINUE
*       The c.m. body carries the chain's mass under the name NAME0; when
*       no member-named body holds a mass (seen at a termination from a
*       restored state), the chain's own index ICH is the c.m. body, and
*       the members must not be placed relative to the origin at rest.
      IF (ICM.EQ.0) THEN
          if(rank.eq.0) WRITE (6,11) ICH, NAME(ICH), BODY(ICH), NAME0,
     &                               IFIRST, NTOT, (NAMEJ(L),L=1,NCH)
   11     FORMAT (' CHTERM: NO C.M. BY NAME, ICH NAME BODY NAME0',
     &            ' IFIRST NTOT NAMEC ',2I8,1P,E11.3,0P,3I8,6I8)
          ICM = ICH
      END IF
*
*       Modify identification list for special cases NCH = 2 & NCH = 3.
      IF (NCH.EQ.2) THEN
          I3 = I1
          I4 = I2
          JLIST(3) = JLIST(1)
          JLIST(4) = JLIST(2)
      ELSE IF (NCH.EQ.3) THEN
          JLIST(4) = JLIST(3)
      END IF
*
*       Ensure ICOMP < JCOMP for KS regularization.
      ICOMP = MIN(JLIST(1),JLIST(2))
      JCOMP = MAX(JLIST(1),JLIST(2))
*
*       Copy final coordinates & velocities to standard variables.
      LK = 0
      DO 20 L = 1,NCH
          DO 15 K = 1,3
              LK = LK + 1
              X4(K,L) = XCH(LK)
              XDOT4(K,L) = VCH(LK)
   15     CONTINUE
   20 CONTINUE
*
*       Quantize the elapsed interval since last step (note: none at TBLOCK).
      TIME2 = T0S(ISUB) + TIMEC - TPREV
      DT8 = (TBLOCK - TPREV)/8.0D0
*
*       Adopt the nearest truncated step (at most 8 subdivisions).
      DT2 = TIME2
      IF (TIME2.GT.0.0D0) THEN
          CALL STEPK(DT2,DTN2)
          DTN = NINT(DTN2/DT8)*DT8
      ELSE
*       Choose negative step if pericentre time < TPREV (cf. iteration).
          DT2 = -DT2
          CALL STEPK(DT2,DTN2)
          DTN = -NINT(DTN2/DT8)*DT8
      END IF
*
*       Update time for new polynomial initializations (also for CMBODY).
      TIME = TPREV + DTN
*
*       Set TIMEC for collision to preserve TIME2 after T0S = TIME in SUBSYS.
      IF (ITERM.LT.0.0) TIMEC = T0S(ISUB) + TIMEC - TIME
*
*       Restrict TIME to current block-step and save for use by KSPERI.
*       With the new TLIST method, here time should be equal to TBLOCK.
C      TIME = MIN(TBLOCK,TIME)
      TIME = TBLOCK
      TIME0 = TIME
*
*       Predict current X & XDOT for c.m. and neighbours to order F3DOT.
      CALL XVPRED(ICM,-1)
      NNB1 = LIST(1,ICH) + 1
      DO 25 L = 2,NNB1
*       Note possibility T0(J) = TIME in routine REDUCE would skip on -2.
          J = LIST(L,ICH)
          CALL XVPRED(J,-1)
   25 CONTINUE
*
*       Copy c.m. coordinates & velocities.
      DO 30 K = 1,3
          CM(K) = X(K,ICM)
          CM(K+3) = XDOT(K,ICM)
   30 CONTINUE
*
*       Set configuration pointers for KS candidates & distant bodies.
      JLIST(7) = I1
      JLIST(8) = I2
      JLIST(9) = I3
      JLIST(10) = I4
      JLIST(11) = I5
      JLIST(12) = I6
*
*       Place new coordinates in the original locations.
      VX2 = 0.0
      DO 40 L = 1,NCH
          J = JLIST(L)
*       Compare global name & subsystem name to restore the mass & T0.
          DO 32 K = 1,NCH
              IF (NAME(J).EQ.NAMEC(K)) THEN
                  BODY(J) = BODYC(K)
                  T0(J) = TIME
              END IF
   32     CONTINUE
*       Transform to global coordinates & velocities using c.m. values.
          LL = JLIST(L+6)
          VJ2 = 0.0
          DO 35 K = 1,3
              X(K,J) = X4(K,LL) + CM(K)
              XDOT(K,J) = XDOT4(K,LL) + CM(K+3)
              X0(K,J) = X(K,J)
              X0DOT(K,J) = XDOT(K,J)
              VJ2 = VJ2 + XDOT(K,J)**2
   35     CONTINUE
          IF (VJ2.GT.VX2) THEN
              VX2 = VJ2
              JX = J
          END IF
   40 CONTINUE
*
*       Energy of the restored members against the chain energy (CHDIAG).
      EKX = 0.0D0
      EPX = 0.0D0
      DO 46 L = 1,NCH
          J = JLIST(L)
          EKX = EKX + 0.5D0*BODY(J)*((XDOT(1,J) - CM(4))**2 +
     &          (XDOT(2,J) - CM(5))**2 + (XDOT(3,J) - CM(6))**2)
          DO 47 LL = L+1,NCH
              JJ = JLIST(LL)
              RIJX = SQRT((X(1,J) - X(1,JJ))**2 +
     &               (X(2,J) - X(2,JJ))**2 + (X(3,J) - X(3,JJ))**2)
              EPX = EPX + BODY(J)*BODY(JJ)/RIJX
   47     CONTINUE
   46 CONTINUE
      IF (rank.eq.0.and.KZ(30).GE.2) THEN
          WRITE (6,48)  TIME+TOFF, NCH, ECH, EKX - EPX, EKX - EPX - ECH,
     &                  SQRT(CM(4)**2 + CM(5)**2 + CM(6)**2),
     &                  (NAME(JLIST(L)),SQRT(XDOT(1,JLIST(L))**2 +
     &                  XDOT(2,JLIST(L))**2 + XDOT(3,JLIST(L))**2),
     &                  L=1,NCH)
   48     FORMAT (' CHDIAG TERM: T NCH ECH EINT DE VCM NAME,V ',
     &            F12.4,I3,1P,4E12.4,6(I8,E10.2))
          WRITE (6,49)  ICM, NAME(ICM), BODY(ICM), T0(ICM), STEP(ICM),
     &                  TIME, TPREV, TIMEC, (CM(K),K=1,6),
     &                  (X0DOT(K,ICM),K=1,3)
   49     FORMAT (' CHDIAG CM: ICM NAME BODY T0 STEP TIME TPREV TIMEC',
     &            ' CM(1-6) X0DOT ',2I8,1P,E11.3,0P,2F13.6,F12.5,2F13.6,
     &            1P,9E12.4)
          call flush(6)
      END IF
*
*       Print diagnostics for high-velocity chain escaper after COLL or COAL.
      IF (rank.eq.0.and.ECH.GT.0.5*BODYM*16.0*ECLOSE) THEN
          WRITE (6,41)  NAME(JX), NCH, ECH, SQRT(VX2)*VSTAR
   41     FORMAT (' CHAIN DISRUPT (high-velocity escaper):  NAME ',
     &         'NCH ECH[NB] V[km/s] ',I7,I4,F8.4,F6.1)
      END IF
*
*       Set one ghost index for skipping neighbour list search.
      JG = ICOMP
      IF (JG.EQ.ICM) JG = JCOMP
*
*       Search all neighbour lists for splitting chain c.m. into components.
      NNB1 = 0
      DO 50 J = IFIRST,NTOT
          NNB2 = LIST(1,J) + 1
          DO 45 L = 2,NNB2
              IF (LIST(L,J).GT.ICM) GO TO 50
*       Form list of all ICM without one ghost and predict X & XDOT to FDOT.
              IF (LIST(L,J).EQ.ICM) THEN
                  DO 42 K = 2,NNB2
                      IF (LIST(K,J).EQ.JG) GO TO 50
   42             CONTINUE
*       Skip subsystem members.
                  DO 44 K = 1,NCH
                      IF (J.EQ.JLIST(K)) GO TO 50
   44             CONTINUE
*       Copy all relevant indices to JPERT (note limit of 5*LMAX).
                  IF (NNB1.LT.5*LMAX) THEN
                      NNB1 = NNB1 + 1
                      JPERT(NNB1) = J
                      CALL JPRED(J,TIME,TIME)
                  END IF
              END IF
   45     CONTINUE
   50 CONTINUE
*
*       Check for stellar collision (only needs coordinates & velocities).
      IF (ITERM.LT.0) THEN
          JLIST(1) = ICOMP
          JLIST(2) = JCOMP
*       See whether re-labelling is required (indices I1 - I4 still local).
          IF (R2(I1,I4).LT.R2(I1,I3).OR.R2(I3,I4).LT.R2(I1,I3)) THEN
              IF (R2(I1,I4).LT.R2(I3,I4)) THEN
*       Switch body #I3 & I4 to give new dominant pair I1 & I3.
                  I = JLIST(4)
                  JLIST(4) = JLIST(3)
                  JLIST(3) = I
              ELSE
*       Set JLIST(7) < 0 to denote that body #I3 & I4 will be new KS pair.
                  JLIST(7) = -1
              END IF
          END IF
*       Define collision distance and indicator for routine CMBODY.
          DMINC = RCOLL
          IPHASE = 9
          GO TO 100
      END IF
*

*       Update subsystem COMMON variables unless last or only case.
      IF (ISUB.LT.NSUB) THEN
          DO 60 L = ISUB,NSUB
              DO 55 K = 1,6
                  BODYS(K,L) = BODYS(K,L+1)
                  NAMES(K,L) = NAMES(K,L+1)
   55         CONTINUE
              T0S(L) = T0S(L+1)
              TS(L) = TS(L+1)
              STEPS(L) = STEPS(L+1)
              RMAXS(L) = RMAXS(L+1)
              ISYS(L) = ISYS(L+1)
   60     CONTINUE
      END IF
*
*       Assign new neighbours for dominant KS and any other members.
      RS0 = RS(ICM)
      CALL NBLIST(ICOMP,RS0)
      DO 65 L = 3,NCH
          J = JLIST(L)
          CALL NBLIST(J,RS0)
   65 CONTINUE
*
*       Replace ICM in neighbour lists by all subsystem members.
      CALL NBREST(ICM,NCH,NNB1)
*
*       Exclude the dominant interaction for c.m. approximation (large FDOT).
      IF (MIN(R2(I1,I3),R2(I2,I4)).GT.CMSEP2*R2(I1,I2)) THEN
          JLIST(1) = JLIST(3)
          JLIST(2) = JLIST(4)
          NNB = 2
          IF (NCH.EQ.3) JLIST(2) = MAX(IFIRST + 4,JLIST(1) + 1)
      ELSE
          NNB = NCH
      END IF
*
      IF (NCH.EQ.2) THEN
          JLIST(1) = MAX(IFIRST + 4,JCOMP + 1)
          NNB = 1
      END IF
*
*       Set dominant F & FDOT on body #ICOMP & JCOMP for #I3 & I4 in FPOLY2.
      IF (NCH.GE.3) THEN
          CALL FCLOSE(ICOMP,NNB)
          CALL FCLOSE(JCOMP,NNB)
      END IF
*
*       See whether a second binary is present (NCH >= 4 & RB < RMIN).
      KS2 = 0
      IF (NCH.GE.4.AND.R2(I3,I4).LT.RMIN2) THEN
*       Accept second KS pair if well separated (> 2) from smallest binary.
          IF (R2(I3,I4).LT.0.25*MIN(R2(I1,I3),R2(I2,I4))) THEN
              IF (MAX(JLIST(3),JLIST(4)).LE.N) THEN
                  KS2 = 1
              END IF
          END IF
      END IF
*
*       Specify global indices of least dominant bodies (I4 = I3 if NCH = 3).
      I3 = JLIST(3)
      I4 = JLIST(4)
      IF (NCH.GE.5) I5 = JLIST(5)
      IF (NCH.EQ.6) I6 = JLIST(6)
*
*       Copy names of all perturbers in case of exchange in KSREG.
      NBC1 = LISTC(1) + 1
      DO 66 L = 2,NBC1
          NAMLC(L) = NAME(LISTC(L))
   66 CONTINUE
*
*       Save global indices of #I3 & I4 for initialization of second KS pair.
      IF (KS2.GT.0) THEN
          NAME3 = NAME(I3)
          NAME4 = NAME(I4)
          JLIST(1) = ICOMP
          JLIST(2) = JCOMP
          CALL FCLOSE(I3,4)
          CALL FCLOSE(I4,4)
      END IF
*
*       Initialize force polynomials & time-steps for body #I3 & #I4.
      IF (NCH.GT.2.AND.KS2.EQ.0) THEN
*     Remove ghost from ghost list
          call delay_remove_tlist(I3,STEP,DTK)
          CALL FPOLY1(I3,I3,0)
          IF (NCH.GE.4) THEN
*     Remove ghost from ghost list
              call delay_remove_tlist(I4,STEP,DTK)
              CALL FPOLY1(I4,I4,0)
              CALL FPOLY2(I4,I4,0)
*     Add I4 into DELAY LIST
              call delay_store_tlist(I4)
              IF (NCH.GE.5.AND.I5.GT.0) THEN
*     Remove ghost from ghost list
                  call delay_remove_tlist(I5,STEP,DTK)
                  CALL FPOLY1(I5,I5,0)
                  CALL FPOLY2(I5,I5,0)
*     Add I5 into DELAY LIST
                  call delay_store_tlist(I5)
                  IF (I5.GT.N) CALL RENEW(I5)
                  IF (NCH.EQ.6) THEN
*     Remove ghost from ghost list
                      call delay_remove_tlist(I6,STEP,DTK)
                      CALL FPOLY1(I6,I6,0)
                      CALL FPOLY2(I6,I6,0)
*     Add I6 into DELAY LIST
                      call delay_store_tlist(I6)
                      IF (I6.GT.N) CALL RENEW(I6)
                  END IF
              END IF
          END IF
          CALL FPOLY2(I3,I3,0)
*     Add I3 into DELAY LIST
          call delay_store_tlist(I3)
          STEP3 = STEP(I3)
          STEP4 = STEP(I4)
*
*       Check re-initialization of dormant super-hard binaries (I3, I4).
          IF (MAX(I3,I4).GT.N) THEN
              I = MAX(I3,I4)
              CALL RENEW(I)
              IF (MIN(I3,I4).GT.N.AND.I3.NE.I4) THEN
                  CALL RENEW(MIN(I3,I4))
              END IF
          END IF
*       Include initialization of #I5/I6 before KS calls change address.
      ELSE IF (NCH.GE.5.AND.I5.GT.0) THEN
*     Remove ghost from ghost list
          call delay_remove_tlist(I5,STEP,DTK)
          CALL FPOLY1(I5,I5,0)
          CALL FPOLY2(I5,I5,0)
*     Add I5 into DELAY LIST
          call delay_store_tlist(I5)
          IF (I5.GT.N) CALL RENEW(I5)
          IF (NCH.EQ.6) THEN
*     Remove ghost from ghost list
              call delay_remove_tlist(I6,STEP,DTK)
              CALL FPOLY1(I6,I6,0)
              CALL FPOLY2(I6,I6,0)
*     Add I6 into DELAY LIST
              call delay_store_tlist(I6)
              IF (I6.GT.N) CALL RENEW(I6)
           END IF
      END IF
*
*       Perform KS regularization of dominant components (ICOMP < JCOMP).
      KSDOM = 0
      IF (JCOMP.LE.N) THEN
          KSDOM = 1
*     Remove ghost from list
         call delay_remove_tlist(ICOMP,STEP,DTK)
         call delay_remove_tlist(JCOMP,STEP,DTK)
          CALL KSREG
*       Restore TIME in case modified by routine KSPERI.
          TIME = TIME0
*       Include optional rectification by standard KS procedure.
          IF (KZ(26).GT.2) THEN
              RX = 0.0
*       Determine chain index of closest pair.
              DO 70 K = 1,NCH-1
                  IF (RINV(K).GT.RX) THEN
                      RX = RINV(K)
                      IM = K
                  END IF
   70         CONTINUE
*       Set dominant pair mass references as IM & IM+1.
              K1 = INAME(IM)
              K2 = INAME(IM+1)
*       Obtain regular values of binding energy and semi-major axis.
              CALL EREL(IM,EB,SEMI)
              HI = -0.5*BODY(NTOT)/SEMI
*       Evaluate total energy explicitly.
              CALL CONST(XCH,VCH,M,NCH,ENER2,ANG,GAM)
              ERR = (ECH - ENER2)/ECH
              EB1 = EB/ECH
              GI = GAMMA(NPAIRS)
*       Rectify KS elements of dominant and weakly perturbed binary.
              IF (EB1.GT.0.9.AND.GI.LT.GMAX) THEN
                  IF (rank.eq.0.and.ABS(ERR).GT.1.0D-08) THEN
                      WRITE (6,72)  NCH, NSTEP1, EB1, SEMI, GI, ERR
   72                 FORMAT (' CHAIN RECTIFY [All in NB]: ',
     &                     'NCH NSTEP EB/ECH SEMI GAMMA ERR ',
     &                     I4,I6,F6.2,1P,3E10.2)
                  END IF
*       Copy new value of H and employ standard rectification.
                  H(NPAIRS) = HI
                  CALL KSRECT(NPAIRS)
              END IF
          END IF
      ELSE
*       Initialize components separately and re-activate dormant binary.
*     Remove ghost from ghost list
          call delay_remove_tlist(ICOMP,STEP,DTK)
          call delay_remove_tlist(JCOMP,STEP,DTK)
          CALL NBLIST(JCOMP,RS0)
          CALL FPOLY1(JCOMP,JCOMP,0)
          CALL FPOLY1(ICOMP,ICOMP,0)
          CALL FPOLY2(ICOMP,ICOMP,0)
          CALL FPOLY2(JCOMP,JCOMP,0)
*     Add icomp and jcomp into DELAY LIST
          call delay_store_tlist(ICOMP)
          call delay_store_tlist(JCOMP)
*       Re-activate once both have a step (as for I3 to I6 above): RENEW
*       takes the unperturbed interval from the step of the c.m., which
*       before FPOLY2 is the ghost marker 2*DTK(1). Both dominant members
*       can be dormant pairs (ICOMP was left dormant, its components
*       without mass for the rest of the run). FPOLY1 and FPOLY2 take a
*       pair without perturbers as its c.m., whether renewed or not.
          CALL RENEW(JCOMP)
          IF (ICOMP.GT.N) CALL RENEW(ICOMP)
      END IF
*
*       Check for high-velocity ejection with outwards hyperbolic motion,
*       from the new KS pair or, when the dominant members stay separate
*       (a dormant pair among them), from their centre of mass.
      RIJ2 = 0.0
      VIJ2 = 0.0
      RDOT = 0.0
      IF (NCH.EQ.3) THEN
          IF (KSDOM.GT.0) THEN
              BDOM = BODY(NTOT)
          ELSE
              BDOM = BODY(ICOMP) + BODY(JCOMP)
          END IF
          DO 74 K = 1,3
              IF (KSDOM.GT.0) THEN
                  XDOM = X(K,NTOT)
                  VDOM = XDOT(K,NTOT)
              ELSE
                  XDOM = (BODY(ICOMP)*X(K,ICOMP) +
     &                    BODY(JCOMP)*X(K,JCOMP))/BDOM
                  VDOM = (BODY(ICOMP)*XDOT(K,ICOMP) +
     &                    BODY(JCOMP)*XDOT(K,JCOMP))/BDOM
              END IF
              RIJ2 = RIJ2 + (X(K,I3) - XDOM)**2
              VIJ2 = VIJ2 + (XDOT(K,I3) - VDOM)**2
              RDOT = RDOT + (X(K,I3) - XDOM)*(XDOT(K,I3) - VDOM)
   74     CONTINUE
          HI = 0.5*VIJ2 - (BODY(I3) + BDOM)/SQRT(RIJ2)
          IF (HI.GT.0.0.AND.RDOT.GT.0.0.AND.KZ(37).GT.0) THEN
               CALL HIVEL(I3)
          END IF
      END IF
*
      IF (rank.eq.0.and.KZ(30).GT.1) THEN
          WRITE (6,75)  TIME+TOFF, I3, I4, NTOT, NAME(I3), NAME(I4),
     &        NAME(NTOT),STEP3, STEP4,STEP(NTOT)
   75     FORMAT (' CHTERM: TIME[NB] I3 I4 ICM1 NI3,4,CM ',
     &     ' STEP(I3,I4,ICM1)[NB] ',F10.4,6I10,1P,3E10.2)
          call flush(6)
      END IF
*
*       Initialize second KS pair if separation is small.
      IF (KS2.GT.0) THEN
          I3 = 0
*       Re-determine the global indices after updating in KSREG.
          DO 80 I = IFIRST,N
              IF (NAME(I).EQ.NAME3) I3 = I
              IF (NAME(I).EQ.NAME4) THEN
                  I4 = I
                  IF (I3.GT.0) GO TO 85
              END IF
   80     CONTINUE
*
*       Define components and perform new regularization.
   85     ICOMP = MIN(I3,I4)
          JCOMP = MAX(I3,I4)
*       Remove ghost from list
          call delay_remove_tlist(ICOMP,STEP,DTK)
          call delay_remove_tlist(JCOMP,STEP,DTK)
          CALL KSREG
          TIME = TIME0
*
          IF (rank.eq.0.and.KZ(30).GT.1) THEN
              WRITE (6,90)  I3, I4, NAME(I3), NAME(I4), STEP(NTOT),
     &          STEPR(NTOT), R(NPAIRS), H(NPAIRS), GAMMA(NPAIRS)
   90         FORMAT (' CHTERM  SECOND BINARY(ICM2)[All in NB]: ',
     &             'I3 I4 NI3,4 STEP STEPR R12 H GAMMA',4I10,1P,5E10.2)
              call flush(6)
          END IF
      END IF
*
*       Replace any old perturbers that have been exchanged in KSREG.
*       Each new KS pair takes the first two single locations and moves
*       the bodies found there; a second pair (KS2) moves two more, so up
*       to four perturbers have a new address (two names were kept).
      NBC1 = LISTC(1) + 1
      DO 93 L = 2,NBC1
          IF (LISTC(L).GE.IFIRST) GO TO 93
          DO 92 J = IFIRST,N
              IF (NAME(J).EQ.NAMLC(L)) LISTC(L) = J
   92     CONTINUE
   93 CONTINUE
*
*       Initialize the perturbers to improve derivatives (same locations).
      DO 95 L = 2,NBC1
          J = LISTC(L)
          IF (J.GT.N.OR.J.LT.IFIRST) GO TO 95
*       Skip ghosts: FPOLY1/FPOLY2 (-> STEPS) would overwrite the ghost
*       markers STEP > DTK(1) and STEPR = 1.0E+06, and DELAY_STORE_TLIST
*       would then re-insert the ghost into the active part of NXTLST
*       (cf. the same guard in CMBODY and COAL).
          IF (BODY(J).EQ.0.0D0) GO TO 95
          DO 94 K = 1,3
              X0DOT(K,J) = XDOT(K,J)
              X0(K,J) = X(K,J)
   94     CONTINUE
*     Remove perturber index first
          call delay_remove_tlist(j,step,dtk)
          CALL FPOLY1(J,J,0)
          CALL FPOLY2(J,J,0)
*     Add index after renew step
          call delay_store_tlist(j)
   95 CONTINUE
*
*       Check minimum two-body distance.
      DMINC = MIN(DMINC,RCOLL)
*
*       Update net binary energy change.
      CHCOLL = CHCOLL + CM(9)
*
*       Update number of DIFSY calls, tidal dissipations & collision energy.
      NSTEPC = NSTEPC + NSTEP1
      NDISS = NDISS + NDISS1
      NSYNC = NSYNC + MAX(ISYNC,0)
      ECOLL = ECOLL + ECOLL1
      EGRAV = EGRAV + ECOLL1
      E(10) = E(10) + ECOLL1
*
*       Reduce subsystem counter and initialize membership & internal energy.
      NSUB = NSUB - 1
      NCH = 0
      ECH = 0.0
*
*       Check for subsystem at last COMMON dump (no restart with NSUB > 0).
      IF (NSUB.EQ.0.AND.KZ(2).GE.1) THEN
          IF (TIME - TDUMP.LT.TIMEC) THEN
              TDUMP = TIME
              CALL MYDUMP(1,2)
          END IF
      END IF
*
*       Set new value of TPREV (note: ensure TIME > TPREV in INTGRT).
*     --03/07/14 23:16-lwang-note---------------------------------------*
***** Note: Same reason as in subint
*  100 IF (ITERM.GE.0) TPREV = TIME - 16.0*DT8
  100 IF (ITERM.GE.0) TPREV = TIME
*     --03/07/14 23:16-lwang-end----------------------------------------*
*     --03/03/14 19:59-lwang-debug--------------------------------------*
***** Note:------------------------------------------------------------**
c$$$      call adjust
c$$$      print*,rank,'nstepi',nstepi,'t',time
c$$$      call flush(6)
c$$$      stop
*     --03/03/14 19:59-lwang-end----------------------------------------*
      RETURN
*
      END
