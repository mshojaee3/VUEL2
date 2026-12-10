import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium")


@app.cell
def _():
    from pathlib import Path
    import marimo as mo
    import matplotlib.pyplot as plt
    import polars as pl

    return Path, mo, pl, plt


@app.cell
def _(Path):
    file = list(Path(__file__).parent.glob("*_state.csv"))[0]
    return (file,)


@app.cell
def _(file, pl):
    data = pl.read_csv(file)
    data
    return (data,)


@app.cell
def _():
    groups = {"membrane": [1, 2, 3], "bending": [4, 5, 6], "shear": [7, 8]}
    return (groups,)


@app.cell
def _(data, pl):
    components = [f"{q}{k}" for q in ("sig", "eps") for k in range(1, 9)]
    extrema = (
        data.select("total_time", "elem", "ip", *components)
        .unpivot(
            components, index=["total_time", "elem", "ip"], variable_name="component"
        )
        .group_by("component", maintain_order=True)
        .agg(
            pl.col("value").min().alias("min"),
            pl.col("elem").get(pl.col("value").arg_min()).alias("min_elem"),
            pl.col("ip").get(pl.col("value").arg_min()).alias("min_ip"),
            pl.col("total_time").get(pl.col("value").arg_min()).alias("min_time"),
            pl.col("value").max().alias("max"),
            pl.col("elem").get(pl.col("value").arg_max()).alias("max_elem"),
            pl.col("ip").get(pl.col("value").arg_max()).alias("max_ip"),
            pl.col("total_time").get(pl.col("value").arg_max()).alias("max_time"),
        )
    )
    extrema
    return


@app.cell
def _(data, mo):
    elems = [str(e) for e in data["elem"].unique().sort()]
    ips = [str(i) for i in data["ip"].unique().sort()]
    elem_sel = mo.ui.dropdown(elems, value=elems[0], label="elem")
    ip_sel = mo.ui.dropdown(ips, value=ips[0], label="ip")
    qty_sel = mo.ui.multiselect(["sig", "eps"], value=["sig"], label="quantity")
    mo.hstack([elem_sel, ip_sel, qty_sel], justify="start")
    return elem_sel, ip_sel, qty_sel


@app.cell
def _(data, elem_sel, groups, ip_sel, mo, pl, plt, qty_sel):
    mo.stop(not qty_sel.value, mo.md("Select `sig` and/or `eps`."))

    ip = int(ip_sel.value)
    point = data.filter(
        (pl.col("elem") == int(elem_sel.value)) & (pl.col("ip") == ip)
    ).sort("total_time")

    # The groups differ by orders of magnitude: one axes per group and quantity
    qtys = [q for q in ("sig", "eps") if q in qty_sel.value]
    fig, axes = plt.subplots(
        len(groups),
        len(qtys),
        sharex=True,
        squeeze=False,
        figsize=(5 * len(qtys), 3.2 * len(groups)),
    )
    for row, group in enumerate(groups):
        for col, q in enumerate(qtys):
            ax = axes[row, col]
            for k in groups[group]:
                ax.plot(point["total_time"], point[f"{q}{k}"], label=f"{q}{k}")
            ax.set_title(f"{group}: {q}")
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize="small")
    for ax in axes[-1, :]:
        ax.set_xlabel("total_time")
    fig.suptitle(f"elem {elem_sel.value}, ip {ip}")
    fig.tight_layout()
    fig
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
