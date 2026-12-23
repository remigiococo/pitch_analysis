from tkinter import filedialog as tkFileDialog
from numpy.fft import rfft
from numpy import argmax, mean, diff, log
#from matplotlib.mlab import find
#from scipy.signal import blackmanharris, fftconvolve
from time import time
import sys
import wave
import struct
import numpy as np
import matplotlib.pyplot as plt
import copy
import math
#try:
#    import soundfile as sf
#except ImportError:
#    from scikits.audiolab import flacread

def mlab_find(condition):
    res, = numpy.nonzero(numpy.ravel(condition))
    return res
		
#from parabolic import parabolic

def blackmanharris(n):
	#return np.array( [1.0 for i in xrange(n)] )
	c = [0.35875, 0.48829, 0.14128, 0.01168]
	duepi_div = (2.0*np.pi)/(n-1)
	w = []
	for i in range(n):
		ph = duepi_div*i
		x = c[0] - c[1]*np.cos(ph) + c[2]*np.cos(2.0*ph) - c[3]*np.cos(3.0*ph)
		w.append(x)
	#return np.ones(n)
	return w

def freq_from_crossings(sig, fs):
    """
    Estimate frequency by counting zero crossings
    """
    # Find all indices right before a rising-edge zero crossing
    indices = mlab_find((sig[1:] >= 0) & (sig[:-1] < 0))

    # Naive (Measures 1000.185 Hz for 1000 Hz, for instance)
    # crossings = indices

    # More accurate, using linear interpolation to find intersample
    # zero-crossings (Measures 1000.000129 Hz for 1000 Hz, for instance)
    crossings = [i - sig[i] / (sig[i+1] - sig[i]) for i in indices]

    # Some other interpolation based on neighboring points might be better.
    # Spline, cubic, whatever

    return fs / mean(diff(crossings))


def freq_from_fft(sig, fs):
    """
    Estimate frequency from peak of FFT
    """
    # Compute Fourier transform of windowed signal
    windowed = sig * blackmanharris(len(sig))
    f = rfft(windowed)

    # Find the peak and interpolate to get a more accurate peak
    i = argmax(abs(f))  # Just use this for less-accurate, naive version
    #true_i = parabolic(log(abs(f)), i)[0]
    true_i = i

    # Convert to equivalent frequency
    return fs * true_i / len(windowed)


def freq_from_autocorr(sig, fs):
    """
    Estimate frequency using autocorrelation
    """
    # Calculate autocorrelation (same thing as convolution, but with
    # one input reversed in time), and throw away the negative lags
    #corr = fftconvolve(sig, sig[::-1], mode='full')
    corr = corr[len(corr)//2:]

    # Find the first low point
    d = diff(corr)
    start = mlab_find(d > 0)[0]

    # Find the next peak after the low point (other than 0 lag).  This bit is
    # not reliable for long signals, due to the desired peak occurring between
    # samples, and other peaks appearing higher.
    # Should use a weighting function to de-emphasize the peaks at longer lags.
    peak = argmax(corr[start:]) + start
    px, py = parabolic(corr, peak)

    return fs / px


def freq_from_HPS(sig, fs):
    """
    Estimate frequency using harmonic product spectrum (HPS)

    """
    windowed = sig * blackmanharris(len(sig))

    #from pylab import subplot, plot, log, copy, show

    # harmonic product spectrum:
    c = abs(rfft(windowed))
    maxharms = 8
    plt.subplot(maxharms, 1, 1)
    plt.plot(log(c))
    for x in range(2, maxharms):
        a = copy.copy(c[::x])  # Should average or maximum instead of decimating
        # max(c[::x],c[1::x],c[2::x],...)
        c = c[:len(a)]
        i = argmax(abs(c))
        #true_i = parabolic(abs(c), i)[0]
        true_i = i
        print('Pass %d: %f Hz' % (x, fs * true_i / len(windowed)))
        c *= a
        plt.subplot(maxharms, 1, x)
        plt.plot(log(c))
    plt.show()

def music_frequencies():
	r = pow(2, 1./12.)
	s = f = 27.5
	t = [f]
	l = ['A', 'A#', 'B', 'C', 'C#', 'D', 'D#', 'E', 'F', 'F#', 'G', 'G#']
	i = 0
	n = 9
	lab = [l[0] + "0"]
	while f < 8000.:
		f *= r
		t.append(f)
		i += 1
		n += 1
		lab.append( l[i%12] + str(int(n/12)) )
	return t, lab

def freq_to_note(
    freq_hz: float,
    a4_hz: float = 440.0,
    use_flats: bool = False,
    include_cents: bool = False,
) -> str:
    """Ritorna la nota musicale più vicina a una frequenza in Hz."""
    if freq_hz <= 0 or not math.isfinite(freq_hz):
        raise ValueError("La frequenza deve essere un numero finito maggiore di 0.")

    note_names = (
        ["C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"]
        if use_flats
        else ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]
    )

    # Numero MIDI continuo rispetto ad A4 (MIDI 69)
    midi_float = 69.0 + 12.0 * math.log2(freq_hz / a4_hz)
    midi_nearest = int(round(midi_float))

    note_name = note_names[midi_nearest % 12]
    octave = (midi_nearest // 12) - 1
    label = f"{note_name}{octave}"

    if include_cents:
        cents = (midi_float - midi_nearest) * 100.0
        label += f" ({cents:+.1f}c)"

    return label

# DA RIFARE PER 2 CANALI !!!    
def on_move(event):
    global last_cell, annot, bins, freqs, sub1
    if event.inaxes != sub1 or event.xdata is None or event.ydata is None:
        if annot.get_visible():
            annot.set_visible(False)
            last_cell = None
            sub1.figure.canvas.draw_idle()
        return

    # Cella più vicina in tempo (bins) e frequenza (freqs)
    ti = int(np.argmin(np.abs(bins - event.xdata)))
    fi = int(np.argmin(np.abs(freqs - event.ydata)))

    if (ti, fi) != last_cell:
        last_cell = (ti, fi)
        val_db = Pxx[fi, ti]
        annot.xy = (bins[ti], freqs[fi])
        annot.set_text(
            f"t = {bins[ti]:.3f} s\n"
            f"f = {freqs[fi]:.1f} Hz\n"
            f"PSD = {val_db:.1f} dB"
        )
        annot.set_visible(True)
        sub1.figure.canvas.draw_idle()
def on_click(event):
    global state

    if event.button != 1:
        return

    fig = sub1.figure
    toolbar = getattr(fig.canvas, "toolbar", None)
    if toolbar is not None and toolbar.mode != "":
        return

    if event.inaxes == sub1:
        channel, annot = 1, annot1
        bins, freqs, Pxx = bins1, freqs1, Pxx_dB_norm1
        other_annot = annot2
    elif sub2 is not None and event.inaxes == sub2:
        channel, annot = 2, annot2
        bins, freqs, Pxx = bins2, freqs2, Pxx_dB_norm2
        other_annot = annot1
    else:
        changed = False
        for annotation in (annot1, annot2):
            if annotation is not None and annotation.get_visible():
                annotation.set_visible(False)
                changed = True
        state["selected_cell"] = None
        if changed:
            fig.canvas.draw_idle()
        return

    if event.xdata is None or event.ydata is None:
        return
    if bins.size == 0 or freqs.size == 0:
        return
    if not (bins[0] <= event.xdata <= bins[-1]
            and freqs[0] <= event.ydata <= freqs[-1]):
        return

    #ti = int(np.argmin(np.abs(bins - event.xdata)))
    #fi = int(np.argmin(np.abs(freqs - event.ydata)))
    ti = round((event.xdata - bins[0]) / (bins[1] - bins[0]))
    fi = round((event.ydata - freqs[0]) / (freqs[1] - freqs[0]))
    ti = np.clip(ti, 0, len(bins) - 1)
    fi = np.clip(fi, 0, len(freqs) - 1)
    cell = (channel, ti, fi)

    if other_annot is not None and other_annot.get_visible():
        other_annot.set_visible(False)
        state["selected_cell"] = None

    if cell == state["selected_cell"] and annot.get_visible():
        annot.set_visible(False)
        state["selected_cell"] = None
    else:
        state["selected_cell"] = cell
        nota = freq_to_note(freqs[fi])
        annot.xy = (bins[ti], freqs[fi])
        annot.set_text(
            f"Canale {channel}\n"
            f"t = {bins[ti]:.3f} s\n"
            f"f = {freqs[fi]:.1f} Hz ({nota})\n"
            f"PSD = {Pxx[fi, ti]:.2f} dB"
        )
        annot.set_visible(True)

    fig.canvas.draw_idle()
    
def on_click0(event):
    global last_cell, annot1, annot2, sub1, sub2, state
    global bins1, freqs1, Pxx_dB_norm1, bins2, freqs2, Pxx_dB_norm2
    global minf1, maxf1, minb1, maxb1, lf1, lb1
    global minf2, maxf2, minb2, maxb2, lf2, lb2
    
    canale = 0
    fig = sub1.figure # default
    if event.inaxes == sub1:
        fig = sub1.figure
        annot = annot1
        bins = bins1
        freqs = freqs1
        Pxx = Pxx_dB_norm1
        canale = 1
        minf, maxf, minb, maxb, lf, lb = minf1, maxf1, minb1, maxb1, lf1, lb1
        #print("click sub1") # debug - togliere
        if annot2 != None and annot2.get_visible():
            annot2.set_visible(False)
            state["selected_cell"] = None
            sub2.figure.canvas.draw_idle()
    elif event.inaxes == sub2:
        fig = sub2.figure
        annot = annot2
        bins = bins2
        freqs = freqs2
        Pxx = Pxx_dB_norm2
        canale = 2
        minf, maxf, minb, maxb, lf, lb = minf2, maxf2, minb2, maxb2, lf2, lb2
        #print("click sub2")
        if annot1.get_visible():
            annot1.set_visible(False)
            state["selected_cell"] = None
            sub1.figure.canvas.draw_idle()
    
    # Ignora click fuori dal subplot, fuori dall'area dati o con strumenti di zoom/pan attivi
    toolbar = getattr(fig.canvas, "toolbar", None)
    if toolbar is not None and toolbar.mode != "":
        #print("exit - toolbar") # debug - togliere
        return

    if (event.inaxes != sub1 and event.inaxes != sub2) or event.xdata is None or event.ydata is None:
        if annot1.get_visible():
            annot1.set_visible(False)
            state["selected_cell"] = None
            sub1.figure.canvas.draw_idle()
        if annot2 != None and annot2.get_visible():
            annot2.set_visible(False)
            state["selected_cell"] = None
            sub2.figure.canvas.draw_idle()
        return
        
    # Solo tasto sinistro (opzionale: rimuovi il controllo se vuoi anche il destro)
    if event.button != 1:
        return

    if not (bins[0] <= event.xdata <= bins[-1] and freqs[0] <= event.ydata <= freqs[-1]):
        return

    #ti = int(np.argmin(np.abs(bins - event.xdata)))
    #fi = int(np.argmin(np.abs(freqs - event.ydata)))
    ti = int( (event.xdata - minb)*lb/(maxb-minb) )
    fi = int( (event.ydata - minf)*lf/(maxf-minf) )
    cell = (ti, fi)

    # Secondo click sulla stessa cella -> chiudi il tooltip
    if cell == state["selected_cell"] and annot.get_visible():
        annot.set_visible(False)
        state["selected_cell"] = None
        fig.canvas.draw_idle()
        return

    state["selected_cell"] = cell
    val_db = Pxx[fi, ti]
    annot.xy = (bins[ti], freqs[fi])
    nota = freq_to_note(freqs[fi])
    annot.set_text(
        f"Canale {canale}\n"
        f"t = {bins[ti]:.3f} s\n"
        f"f = {freqs[fi]:.1f} Hz ({nota})\n"
        f"PSD = {val_db:.2f} dB"
    )
    annot.set_visible(True)
    fig.canvas.draw_idle()
    
def set_annot(ax):
    annot = ax.annotate(
        "",
        xy=(0, 0),
        xytext=(14, 14),
        textcoords="offset points",
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="gray", alpha=0.95),
        arrowprops=dict(arrowstyle="->", lw=0.8),
    )
    annot.set_visible(False)
    return annot

annot1 = None
annot2 = None
bins1 = None
bins2 = None
freqs1 = None
freqs2 = None
Pxx_dB_norm1 = None
Pxx_dB_norm2 = None
last_cell = None
state = {"selected_cell": None}

if len(sys.argv) > 1:	
	filename = sys.argv[1]
else:
	filename = tkFileDialog.askopenfilename(filetypes=(('wav files','*.wav'),('All files','*.*')))

print('Reading file "%s"\n' % filename)
f = wave.open(filename,'r')
#signal = f.readframes(f.getnframes())
bps = f.getsampwidth()
nfr = max(f.getnframes(), 8192)
nch = f.getnchannels()
fs = f.getframerate()
print(nfr, bps, nch, fs)
tmps = f.readframes(nfr)
framesize = bps*nch
tmp = []
tmp2 = []
offset = 0
if bps == 1:
	for k in range(nfr):
		tmp.append( struct.unpack('b',tmps[offset:offset+bps])[0] )
		if nch == 2:
			tmp2.append( struct.unpack('b',tmps[offset+bps:offset+2*bps])[0] )
		offset += framesize
elif bps == 2:
	for k in range(nfr):
		tmp.append( struct.unpack('h',tmps[offset:offset+bps])[0] )
		if nch == 2:
			tmp2.append( struct.unpack('h',tmps[offset+bps:offset+2*bps])[0] )
		offset += framesize
totsignal = np.array(tmp) / 32767.0
totsignal2 = np.array(tmp2) / 32767.0
print(len(totsignal), len(totsignal2))

f.close()

#plot
#plt.subplot(211)
#plt.plot(totsignal)
#plt.subplot(212)
#plt.plot(totsignal2)
#plt.show()
#sys.exit(0)

mfrq,mlab=music_frequencies()
#print mfrq

#spectrogram
#winsize = 16384
#ovlp=winsize-8820
mycm='gist_heat' # COLORMAP
# alcune colormap disponibili 'gray', 'gist_gray', 'gist_yarg', 'Spectral', 'seismic', 'cool'
# 'bone', 'BuGn', 'gist_heat'
# None per usare la colormap di default
winsize = 8192
ovlp=winsize-128
if nch == 2:
	sub1 = plt.subplot(211)
else:
	sub1 = plt.subplot()
annot1 = set_annot(sub1)    
#    
# spettrogramma	
#
Pxx1, freqs1, bins1, im1 = sub1.specgram(totsignal, NFFT=winsize, noverlap=ovlp, Fs=fs, scale='dB', mode='psd', cmap=mycm)
Pxx_dB_norm1 = 10 * np.log10(Pxx1 / np.max(Pxx1))
minf1, maxf1, minb1, maxb1, lf1, lb1 = min(freqs1), max(freqs1), min(bins1), max(bins1), len(freqs1), len(bins1)
#print(bins1) # debug - togliere !!!
#print(freqs1)
sub1.set_yscale('symlog')
sub1.set_yticks(mfrq)
sub1.set_yticklabels(mlab)
sub1.grid(True, axis='y')
sub1.set_ylim([25., 8000.])
#sub1.figure.canvas.mpl_connect("motion_notify_event", on_move)
#sub1.figure.canvas.mpl_connect("button_press_event", on_click)
if nch == 2:
    sub2 = plt.subplot(212, sharey=sub1, sharex=sub1)
    annot2 = set_annot(sub2)
    Pxx2, freqs2, bins2, im2 = sub2.specgram(totsignal2, NFFT=winsize, noverlap=ovlp, Fs=fs, scale='dB', mode='psd', cmap=mycm)
    Pxx_dB_norm2 = 10 * np.log10(Pxx2 / np.max(Pxx2))
    minf2, maxf2, minb2, maxb2, lf2, lb2 = min(freqs2), max(freqs2), min(bins2), max(bins2), len(freqs2), len(bins2)
    sub2.set_yscale('symlog')
    sub2.set_yticks(mfrq)
    sub2.set_yticklabels(mlab)
    sub2.grid(True, axis='y')
    sub2.set_ylim([25., 8000.])
sub1.figure.canvas.mpl_connect("button_press_event", on_click) # canvas e' comune a sub1 e sub2
plt.subplots_adjust(top=0.95, bottom=0.05, hspace=0.10)	
plt.show()
sys.exit(0)

print('Calculating frequency from FFT:', end=' ')
start_time = time()
print('%f Hz' % freq_from_fft(signal, fs))
print('Time elapsed: %.3f s\n' % (time() - start_time))

print('Calculating frequency from zero crossings:', end=' ')
start_time = time()
print('%f Hz' % freq_from_crossings(signal, fs))
print('Time elapsed: %.3f s\n' % (time() - start_time))

#print 'Calculating frequency from autocorrelation:',
#start_time = time()
#print '%f Hz' % freq_from_autocorr(signal, fs)
#print 'Time elapsed: %.3f s\n' % (time() - start_time)

print('Calculating frequency from harmonic product spectrum:')
start_time = time()
freq_from_HPS(signal, fs)
print('Time elapsed: %.3f s\n' % (time() - start_time))