from fastapi import FastAPI
from pydantic import BaseModel
import json
app = FastAPI()
class MiniData(BaseModel):
    class Config:
        extra = "allow"
@app.post("/miniserver")
async def receive_miniserver(data: MiniData):
    with open("miniserver_data.json", "w") as f:
        json.dump(data.dict(), f)
    return {"ok": True}
