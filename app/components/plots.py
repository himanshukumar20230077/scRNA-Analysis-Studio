"""Helper functions for displaying saved pipeline plots and downloadable tables in Streamlit."""
from pathlib import Path
from typing import Optional
import pandas as pd
import streamlit as st


def display_saved_plot(plot_path: str, caption: str) -> None:
    """Renders a PNG plot from disk if it exists, or shows an informative notice."""
    p = Path(plot_path)
    if p.exists() and p.stat().st_size > 0:
        st.image(str(p), caption=caption, use_container_width=True)
        with open(p, "rb") as fh:
            st.download_button(
                label=f"Download {p.name}",
                data=fh.read(),
                file_name=p.name,
                mime="image/png",
                key=f"dl_img_{p.name}",
            )
    else:
        st.info(f"Plot `{p.name}` has not been generated yet. Click the module execution button to create it.")


def display_saved_table(csv_path: str, title: str, max_rows: int = 50) -> None:
    """Displays a CSV result table and provides a one-click CSV download button."""
    p = Path(csv_path)
    if p.exists() and p.stat().st_size > 0:
        df = pd.read_csv(p)
        st.subheader(title)
        st.dataframe(df.head(max_rows), use_container_width=True)
        st.download_button(
            label=f"Download Full {p.name} ({len(df)} rows)",
            data=df.to_csv(index=False).encode("utf-8"),
            file_name=p.name,
            mime="text/csv",
            key=f"dl_csv_{p.name}",
        )
    else:
        st.info(f"Table `{p.name}` is not available yet.")
