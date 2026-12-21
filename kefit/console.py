"""Console output of kefit-run: detail lines, important lines, and one progress bar.

  info(text)    detail; only shown with kefit-run --verbose
  always(text)  warnings, safety messages, the start and the result; always shown
  start_bar(label, total), step_bar(), end_bar()
                progress bar of the current step. Only drawn on a terminal, so a log file
                (nohup, "> run.log") never contains bars.

Lines may come from several threads (--jobs): every write holds the same lock, and the bar is
wiped before a line is printed and drawn again below it.
"""
import sys
import time
import threading

quiet = False                      # kefit-run sets this, unless --verbose
WIDTH = 30                         # characters

_lock = threading.RLock()
_bar = None                        # {'label', 'done', 'total', 'start'} while a bar is shown


def always(text=''):
    with _lock:
        _wipe()
        print(text, flush=True)
        _draw()


def info(text=''):
    if not quiet:
        always(text)


def start_bar(label, total):
    global _bar
    with _lock:
        end_bar()
        if total and sys.stderr.isatty():
            _bar = {'label': label, 'done': 0, 'total': total, 'start': time.time()}
            _draw()


def step_bar():
    with _lock:
        if _bar:
            _bar['done'] += 1
            _draw()


def end_bar():
    """Leave the bar as it is on screen and continue on the next line."""
    global _bar
    with _lock:
        if _bar:
            _draw()
            sys.stderr.write('\n')
            sys.stderr.flush()
            _bar = None


def _wipe():
    if _bar:
        sys.stderr.write('\r\x1b[K')            # to the start of the line, clear it
        sys.stderr.flush()


def _draw():
    if not _bar:
        return
    done, total, spent = _bar['done'], _bar['total'], time.time() - _bar['start']
    filled = WIDTH * done // total
    text = (f'  {_bar["label"]:<14s} [{"#" * filled}{"-" * (WIDTH - filled)}] {done}/{total}  '
            f'{_clock(spent)}')
    if 0 < done < total:
        text += f', about {_clock(spent / done * (total - done))} left'
    sys.stderr.write('\r\x1b[K' + text)
    sys.stderr.flush()


def _clock(seconds):
    return f'{int(seconds) // 60}:{int(seconds) % 60:02d}'
