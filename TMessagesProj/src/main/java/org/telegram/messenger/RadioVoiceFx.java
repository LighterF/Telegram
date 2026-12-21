package org.telegram.messenger;

public final class RadioVoiceFx {
    private static final double SR = 8000.0;
    private static final double LN10 = Math.log(10.0);

    private final double[] segX = new double[64];
    private final double[] segY = new double[64];
    private final double[] segA = new double[64];
    private final double[] segB = new double[64];
    private double inMinLin;
    private double outMinLin;

    private double volume;
    private final double[] delayBuf = new double[400];
    private int delayIdx;
    private int delayCnt;
    private double odLastIn;
    private double odLastOut;
    private double attack;
    private double decay;

    private double sampleRate;
    private double step;
    private final double[] bqB0 = new double[4];
    private final double[] bqB1 = new double[4];
    private final double[] bqB2 = new double[4];
    private final double[] bqA1 = new double[4];
    private final double[] bqA2 = new double[4];
    private final double[][] dn = new double[4][4];
    private final double[][] up = new double[4][4];
    private final double[] y8Ring = new double[16];
    private double prevF;
    private long y8Count;
    private long hostCount;
    private boolean initialized;

    public RadioVoiceFx() {
        buildTransfer();
    }

    private void buildTransfer() {
        final double[] inPts = {-60, -30, -20, -5, -2};
        final double[] outPts = {-60, -10, -8, -8, -8};
        for (int i = 0; i < 5; i++) {
            segX[2 * (i + 1)] = inPts[i];
            segY[2 * (i + 1)] = outPts[i] - inPts[i];
        }
        int num = 6;
        final double outGainDb = -8.0;
        final double curveDb = 0.01;
        segX[0] = segX[2] - 2 * curveDb;
        segY[0] = segY[2];
        num++;
        final double l = LN10 / 20.0;
        for (int i = 0; i < 2 * num; i += 2) {
            segY[i] += outGainDb;
            segX[i] *= l;
            segY[i] *= l;
        }
        final double radius = curveDb * l;
        int i;
        for (i = 4; i < 2 * num && segX[i - 2] != 0.0; i += 2) {
            int line1 = i - 4;
            int curve = i - 3;
            int line2 = i - 2;
            int line3 = i;
            segA[line1] = 0;
            segB[line1] = (segY[line2] - segY[line1]) / (segX[line2] - segX[line1]);
            segA[line2] = 0;
            segB[line2] = (segY[line3] - segY[line2]) / (segX[line3] - segX[line2]);
            double theta = Math.atan2(segY[line2] - segY[line1], segX[line2] - segX[line1]);
            double len = Math.sqrt(Math.pow(segX[line2] - segX[line1], 2.0) + Math.pow(segY[line2] - segY[line1], 2.0));
            double r = radius < len ? radius : len;
            double curveX = segX[line2] - r * Math.cos(theta);
            double curveY = segY[line2] - r * Math.sin(theta);
            theta = Math.atan2(segY[line3] - segY[line2], segX[line3] - segX[line2]);
            len = Math.sqrt(Math.pow(segX[line3] - segX[line2], 2.0) + Math.pow(segY[line3] - segY[line2], 2.0));
            r = radius < len / 2 ? radius : len / 2;
            double x = segX[line2] + r * Math.cos(theta);
            double y = segY[line2] + r * Math.sin(theta);
            double cx = (curveX + segX[line2] + x) / 3;
            double cy = (curveY + segY[line2] + y) / 3;
            segX[line2] = x;
            segY[line2] = y;
            double in1 = cx - curveX;
            double out1 = cy - curveY;
            double in2 = segX[line2] - curveX;
            double out2 = segY[line2] - curveY;
            segA[curve] = (out2 / in2 - out1 / in1) / (in2 - in1);
            segB[curve] = out1 / in1 - segA[curve] * in1;
            segX[curve] = curveX;
            segY[curve] = curveY;
        }
        segX[i - 3] = 0;
        segY[i - 3] = segY[i - 2];
        inMinLin = Math.exp(segX[2]);
        outMinLin = Math.exp(segY[2]);
    }

    private double transfer(double inLin) {
        if (inLin <= inMinLin) {
            return outMinLin;
        }
        double inLog = Math.log(inLin);
        int idx = 1;
        while (inLog > segX[idx + 1]) {
            idx++;
        }
        inLog -= segX[idx];
        double outLog = segY[idx] + inLog * (segA[idx] * inLog + segB[idx]);
        return Math.exp(outLog);
    }

    private void resetCore() {
        volume = Math.pow(10.0, -7.0 / 20.0);
        attack = 1.0 - Math.exp(-1.0 / (SR * 0.02));
        decay = 1.0 - Math.exp(-1.0 / (SR * 0.5));
        delayIdx = 0;
        delayCnt = 0;
        odLastIn = 0;
        odLastOut = 0;
        for (int i = 0; i < 400; i++) {
            delayBuf[i] = 0;
        }
    }

    public void reset(double rate) {
        sampleRate = rate > 0 ? rate : 48000.0;
        step = SR / sampleRate;
        resetCore();
        for (int k = 0; k < 4; k++) {
            double q = k == 0 ? 0.50979558 : k == 1 ? 0.60134489 : k == 2 ? 0.89997622 : 2.56291545;
            double w0 = 2.0 * Math.PI * 3600.0 / sampleRate;
            double alpha = Math.sin(w0) / (2.0 * q);
            double c = Math.cos(w0);
            double b0 = (1 - c) / 2;
            double b1 = 1 - c;
            double b2 = (1 - c) / 2;
            double a0 = 1 + alpha;
            double a1 = -2 * c;
            double a2 = 1 - alpha;
            bqB0[k] = b0 / a0;
            bqB1[k] = b1 / a0;
            bqB2[k] = b2 / a0;
            bqA1[k] = a1 / a0;
            bqA2[k] = a2 / a0;
            for (int s = 0; s < 4; s++) {
                dn[k][s] = 0;
                up[k][s] = 0;
            }
        }
        for (int i = 0; i < 16; i++) {
            y8Ring[i] = 0;
        }
        prevF = 0;
        y8Count = 0;
        hostCount = 0;
        initialized = true;
    }

    private double core8k(double x) {
        double d = Math.abs(x) - volume;
        volume += d * (d > 0.0 ? attack : decay);
        double gain = transfer(volume);
        double y;
        if (delayCnt >= 400) {
            double o = delayBuf[delayIdx] * gain;
            if (o > 1.0) o = 1.0;
            else if (o < -1.0) o = -1.0;
            delayBuf[delayIdx] = x;
            delayIdx++;
            if (delayIdx >= 400) delayIdx = 0;
            y = o;
        } else {
            delayBuf[delayIdx] = x;
            delayIdx++;
            if (delayIdx >= 400) delayIdx = 0;
            delayCnt++;
            return 0.0;
        }
        final double g = 17.78279410038923;
        final double colour = 0.1;
        double d0 = y;
        double od = d0 * g + colour;
        if (od < -1.0) od = -2.0 / 3.0;
        else if (od > 1.0) od = 2.0 / 3.0;
        else od = od - od * od * od * (1.0 / 3.0);
        odLastOut = od - odLastIn + 0.995 * odLastOut;
        odLastIn = od;
        double out = (d0 * 0.5 + odLastOut * 0.75) * 1.7782794100389228;
        if (out > 1.0) out = 1.0;
        else if (out < -1.0) out = -1.0;
        return out;
    }

    private double bq(int k, double x, double[] st) {
        double y = bqB0[k] * x + bqB1[k] * st[0] + bqB2[k] * st[1] - bqA1[k] * st[2] - bqA2[k] * st[3];
        st[1] = st[0];
        st[0] = x;
        st[3] = st[2];
        st[2] = y;
        return y;
    }

    public void process(short[] samples, int count) {
        if (!initialized) {
            reset(48000.0);
        }
        final double ratio = sampleRate / SR;
        for (int i = 0; i < count; i++) {
            long gi = hostCount + i;
            double fl = samples[i] / 32768.0;
            for (int k = 0; k < 4; k++) {
                fl = bq(k, fl, dn[k]);
            }
            while ((double) y8Count * ratio <= (double) gi + 1e-9) {
                double tt = (double) y8Count * ratio;
                double frac = tt - ((double) gi - 1.0);
                if (frac < 0) frac = 0;
                else if (frac > 1) frac = 1;
                double xd = prevF + (fl - prevF) * frac;
                double y8 = core8k(xd);
                y8Ring[(int) (y8Count & 15)] = y8;
                y8Count++;
            }
            prevF = fl;
            double t8 = (double) gi * step - 1.0;
            double ov = 0.0;
            if (t8 >= 0) {
                long i0 = (long) Math.floor(t8);
                double fr = t8 - (double) i0;
                if (y8Count > i0 + 1 && i0 >= y8Count - 15) {
                    double a = y8Ring[(int) (i0 & 15)];
                    double b = y8Ring[(int) ((i0 + 1) & 15)];
                    ov = a + (b - a) * fr;
                }
            }
            for (int k = 0; k < 4; k++) {
                ov = bq(k, ov, up[k]);
            }
            if (ov > 1.0) ov = 1.0;
            else if (ov < -1.0) ov = -1.0;
            double v = ov * 32767.0;
            if (v > 32767.0) v = 32767.0;
            else if (v < -32768.0) v = -32768.0;
            samples[i] = (short) (int) Math.rint(v);
        }
        hostCount += count;
    }
}
