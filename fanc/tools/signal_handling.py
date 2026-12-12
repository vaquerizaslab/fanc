import signal
from fanc.config import config


class TrappedSignalException(Exception):
    pass


# trap signals requested by user and throw custom exception
def _trapped_signal_handler(signum, frame):
    try:
        message = "Trapped signal {} ({})".format(signum, signal.Signals(signum).name)
    except AttributeError:
        message = "Trapped signal {}".format(signum)

    raise TrappedSignalException(message)


# handlers that were active before enable_signal_traps, by signal number
_previous_handlers = dict()


def enable_signal_traps(signal_names=config.trap_signals):
    for signal_name in signal_names:
        s = getattr(signal, signal_name)
        previous = signal.signal(s, _trapped_signal_handler)
        if previous is not _trapped_signal_handler:
            _previous_handlers[s] = previous


def disable_signal_traps(signal_names=config.trap_signals):
    """Restore the handlers that were active before enable_signal_traps."""
    for signal_name in signal_names:
        s = getattr(signal, signal_name)
        previous = _previous_handlers.pop(s, signal.SIG_DFL)
        signal.signal(s, signal.SIG_DFL if previous is None else previous)
