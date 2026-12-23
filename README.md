# Heat Exchanger Fouling Monitor

`Python · heat transfer · forecasting · fault detection`

Deposits slowly make a heat exchanger less effective. **How dirty is it, when should it be cleaned, and can the sensors be trusted?**

![Demo](assets/demo.gif)

*The forecast cleaning date settling down as readings arrive.*

> The data is simulated so that anyone can run the project and check the answer.

## What I found

- Fouling is tracked to within **2.0% of the cleaning limit** on average, despite noisy sensors and changing flows.
- After 60 days, the forecast says to clean on **day 143**. The true answer is day 143.
- A temperature sensor that starts drifting on day 300 is **caught on day 310**, when it is only 0.6 °C out.
- The cheapest plan is to clean **every 140 days**, at $663 a day. Cleaning once a year costs $942 a day.

## Results

### From noise to signal

![From noise to signal](assets/1_fouling.png)

The outlet temperature moves with flow and inlet conditions, so it says little on its own. Correcting for those reveals a steady climb and both cleanings.

### Is a sensor drifting?

![Is a sensor drifting?](assets/2_sensor_drift.png)

Heat lost by the hot side should equal heat gained by the cold side. CUSUM adds up small, repeated mismatches until they are clearly not chance. The score is cut off at 60.

### How often to clean

![How often to clean](assets/3_cleaning_interval.png)

Frequent cleaning costs maintenance money; rare cleaning wastes fuel. The curve is flat near the minimum, so the exact date can fit the plant's schedule.

## How it works

1. **Create a year of readings.** 2,190 readings from a counter-current exchanger, with noise, changing flows, two cleanings and one drifting sensor.
2. **Calculate fouling.** The log-mean temperature difference gives the actual heat transfer coefficient, which is compared with the clean value at the same flow.
3. **Forecast.** A straight-line fit since the last cleaning predicts when the limit will be reached.
4. **Check the sensors.** The measured cold outlet is compared with the value the heat balance expects.
5. **Find the best interval** by balancing lost heat against the cost of cleaning.

## Run it

Needs Python 3.11 or newer. It takes about a minute.

```bash
pip install -r requirements.txt
python run.py            # rebuilds every chart and result
python test_project.py   # runs the checks
```

## Checks

- Heat lost equals heat gained
- A known fouling level is recovered exactly when there is no noise
- The forecast is exact on a perfect line
- The drift alarm comes after the drift starts, never before

## Limits and assumptions

- The data is simulated, and fouling grows in a straight line. Real fouling can level off or jump.
- Fuel at $8/GJ and $45,000 per cleaning are assumptions and drive the best interval.
- The hot-side sensors are trusted. If one of those drifted, the alarm would ring but could not say which sensor was wrong.

## Files

| File | What it holds |
|---|---|
| `run.py` | Data, analysis and charts |
| `style.py` | Chart style |
| `test_project.py` | Automated checks |
| `assets/` | Charts and demo |
| `results/` | Tables and `metrics.json`, the source of every number above |
