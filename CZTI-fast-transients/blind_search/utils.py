import numpy as np
import numpy.typing as npt
from sortedcontainers import SortedList

def median_filter(array: npt.NDArray, mask: npt.NDArray[np.bool_], window_length: int) -> npt.NDArray:
    
    halfwidth = window_length // 2
    arr_filt = np.zeros_like(array)
    
    # # Implementation 1
    # padded_array = np.pad(array, halfwidth, mode='reflect')
    # shape = (len(array), window_length)
    # strides = (padded_array.strides[0], padded_array.strides[0])
    
    # sliding_windows = np.lib.stride_tricks.as_strided(padded_array, shape=shape, strides=strides)
    # arr_filt = np.median(sliding_windows, axis=1)

    # Implementation 2
    lst = SortedList(array[:halfwidth+1][~mask[:halfwidth+1]])
    for i in range(len(array)):

        if len(lst) == 0:
            arr_filt[i] = np.nan
        elif len(lst) % 2 == 0:
            arr_filt[i] = (lst[len(lst) // 2 - 1] + lst[len(lst) // 2]) / 2.0     # type: ignore
        else:
            arr_filt[i] = lst[(len(lst) - 1) // 2]

        if i >= halfwidth and not mask[i-halfwidth]: 
            ind = lst.index(array[i-halfwidth])
            lst.pop(ind)
        if i+1+halfwidth < len(array) and not mask[i+1+halfwidth]:
            lst.add(array[i+1+halfwidth])

    return arr_filt

def list_to_str(lst: list) -> str:
    to_return = "["
    for i, val in enumerate(lst):
        if i != 0: to_return += ","
        if isinstance(val, tuple):
            to_return += f"({val[0]},{val[1]})"
        else:
            to_return += f"{val}"
    to_return += "]"
    return to_return

def str_to_list(string: str) -> list[str]:
    return string[1:-1].split(',')
